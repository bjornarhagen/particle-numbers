"""Audit the continuation, error control and sign at every checkpoint."""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt, lcm
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent
S = 2**80
D = 2**128
OUT = 10**12
R = isqrt(15*D**2//16)


def location(name):
    if (BASE/name).is_file():
        return BASE/name
    return BASE.parent/{"steps156.csv": "156-persist/steps.csv",
                        "propagation.csv": "168-scale/propagation.csv",
                        "replay156.py": "156-persist/check.py"}[name]


def read(name):
    csv.field_size_limit(1000000)
    with location(name).open(newline="") as f:
        yield from csv.DictReader(f)


def endpoints(rows):
    result = []
    for column in zip(*rows):
        value = derivative = 0
        for coefficient in reversed(column):
            derivative += value
            value += coefficient
        result.append((value, derivative))
    return result


def polynomial(row, size, count):
    flat = list(map(int, row["coefficients"].split()))
    assert len(flat) == size*count and max(map(abs, flat)) <= 16*S
    return [flat[i:i+size] for i in range(0, len(flat), size)]


def costs(row):
    answer = tuple(int(row[k]) for k in ("upper", "lower", "integral"))
    assert answer[0] >= answer[1] >= 0 and answer[2] >= 0
    return answer


def root_up(n, d=1):
    r = isqrt(n//d)
    return r+(r*r*d < n)


def start(replay):
    candidates = [row for row in read("steps156.csv") if row["id"] == "2" and row["step"] == "208"]
    assert len(candidates) == 1
    y = int(candidates[0]["Y128"])
    assert 4096*y < D
    last = endpoints(polynomial(candidates[0], 257, 17))
    for i, row in enumerate(read("propagation.csv"), 209):
        assert int(row["step"]) == i
        a = polynomial(row, 257, 17)
        assert last == list(zip(a[0], a[1]))
        status, y = replay["interval"](y, costs(row), 16, 16, S)
        assert status == "pass"
        last = endpoints(a)
    assert i == 320
    keep, dropped = [], 0
    for k, (x, dx) in enumerate(last, -128):
        if abs(k) <= 64:
            keep.append((x, dx*2))
        else:
            q = 16*dx+F(x, 4)
            dropped += q*q+F(k*k+36, 16)*x*x
    scaled = dropped*(D//S)**2
    y += root_up(scaled.numerator, scaled.denominator)
    assert 4096*y < D
    return keep, y


def proof():
    assert R*R <= 15*D*D//16 < (R+1)**2
    # Squaring 15+2n²/15 leaves the nonnegative term 4n⁴/225.
    assert 2*15*F(2, 15) == 4
    assert F(1, 16)*(1-F(2, 15)) == F(13, 240) > F(".23")**2
    assert 4*F(13, 240) > F(1, 16)
    assert F(".23")**2*(144-F(10000, 529))**2 > (8*F(22, 7))**2*F(15, 13)
    assert F(29, 16) < F(9, 4) and F(31, 16) < 4
    delta = F(12, 20000)
    assert F(1, 16)+6*delta+3*delta**2 < F(".15")*F(".46")
    assert 12*(3+delta) < 160*F(".23")
    assert F(".2")-F(160, 4000) == F(".16")
    assert 1+F(".1")/F(".23") < F(3, 2)
    lower = isqrt(229*D**2)-15*D
    upper = lower+1
    t = [lower//2, (upper+1)//2]
    nu = [isqrt(lower*D//16), root_up(upper*D, 16)]
    assert 0 < t[0] < t[1] < D
    assert 9*D < 100*nu[0] <= 100*nu[1] < 10*D
    return t, nu


def rotate(row, shift=0):
    # Index -64 in the unrotated Fourier series moves to -63.
    band = [0, 0]+[v*(D//S) for v in row]
    band[65] += shift
    return band


def advance(rows, bound, error):
    if error is None:
        return None
    even_total = odd_total = 0
    for j, row in enumerate(rows):
        v = rotate(row, 0 if j else R)
        even_total += sum(abs(x+y) for x, y in zip(v, reversed(v)))
        odd_total += sum(abs(x-y) for x, y in zip(v, reversed(v)))
    a = F(even_total+2, 2*D)+F(1, 2048)
    b = F(odd_total, 2*D)+F(1, 2048)
    lipschitz = 3*(a+1)**2+3*b*b+2*b-3
    growth = (F(1, 16)+lipschitz)*F(50, 23)-F(1, 4)
    addition = F(bound, 2**247*lcm(*range(1, 38)))
    e = F(error, D)
    if growth >= 64:
        return None
    if growth >= 0:
        result = (e+addition)*((64+growth)/(64-growth))**4
    else:
        result = e*8/(8-growth)+addition
    rounded = ceil(D*result)
    if max(e+addition, F(rounded, D)) >= F(1, 24576):
        return None
    return rounded


def assess(last, error, constants):
    if error is None:
        return [None]*6
    values = rotate([x for x, dx in last], R)
    speeds = rotate([8*dx for x, dx in last])
    momentum = [4*v+x for v, x in zip(speeds, values)]
    # 32 D² E² via the individual stiffness matrices.
    square = 60*values[65]**2+2*sum(m*m for m in momentum)
    for i in range(1, 66):
        x, y = values[65+i], values[65-i]
        a, b = x+y, x-y
        square += (i*i+30)*a*a+i*i*b*b-4*i*a*b
    h = ceil(F(OUT*(root_up(square, 32)+error+2), D))
    projections = []
    t_range, nu_range = constants
    for t in t_range:
        def inner(v):
            return t*(v[66]+v[64])+D*(v[66]-v[64])
        for nu in nu_range:
            projections.append(F(D*inner(momentum)+4*nu*inner(values), 8*D**3))
    shift = F(3*error, 2*D)
    lo = floor(OUT*(min(projections)-shift))
    hi = ceil(OUT*(max(projections)+shift))
    if h > OUT//20000:
        return [h, lo, hi, None, None, None]
    tail = F(h*h*4000, OUT)
    a, b = floor(lo-tail), ceil(hi+tail)
    return [h, lo, hi, a, b, 1 if a > 0 else -1 if b < 0 else 0]


def verify(details, full):
    bounds = proof()
    replay = run_path(str(location("replay156.py")))
    last, e = start(replay)
    if details:
        print("316 error at 20 after truncation times 2^128", e)
    prior, first_failed, lost = e, None, None
    expected = []
    for j, row in enumerate(read("steps.csv"), 1):
        assert list(row) == "step upper lower integral E128 control coefficients".split()
        assert int(row["step"]) == j
        a = polynomial(row, 129, 13)
        assert list(zip(a[0], a[1])) == last
        terms = costs(row)
        if full:
            assert replay["full_bounds"](a, 64, 12, 8, S) == terms, j
            if not j % 32:
                print("316 verified residual through", 20+j//8, flush=True)
        if first_failed is None:
            status, prior = replay["interval"](prior, terms, 12, 8, S)
            assert row["control"] == status
            if status != "pass":
                first_failed = j
        else:
            assert row["control"] == ""
        e = advance(a, terms[2], e)
        if e is None and lost is None:
            lost = j
        assert row["E128"] == ("" if e is None else str(e))
        last = endpoints(a)
        if j >= 256 and j % 32 == 0:
            expected.append([20+j//8]+assess(last, e, bounds))
    assert j == 416 and len(expected) == 6
    with (BASE/"capture.csv").open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == "time H12 R_lower R_upper C_lower C_upper sign".split()
        observed = [[int(v) if v else None for v in row] for row in rows]
    assert expected == observed
    signs = {row[-1] for row in observed if row[-1]}
    assert len(signs) <= 1
    if details:
        for row in observed:
            print("316 checkpoint", row)
        print("316 old bound first failed step", first_failed, "new bound first failed step", lost)
        print("316 lost old bound before 72", first_failed is not None and first_failed < 416)
        print("316 success at 72", bool(observed[-1][-1]))
    # Require the published outcomes as well as consistency of the tables.
    assert lost is None, "The continuation must remain certified through time 72."
    assert first_failed == 276, "The old estimate first failed at time 54.5."
    assert [row[-1] for row in observed] == [None, None, None, -1, -1, -1]
    assert all(row[5] < 0 for row in observed[-3:]), "Missing strict negative C bound."
    print("316 checked 416 steps and six checkpoints. Certified signs", sorted(signs))
    if not full:
        print("Use --replay for the independent check of all 416 residuals.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    verify(args.details, args.replay)
