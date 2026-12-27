"""Check the signed response determinant by rational midpoint quadrature."""
import argparse
import csv
from fractions import Fraction as R
from math import ceil, factorial
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
PATH = HERE/"check189.py"
AUDIT = runpy.run_path(str(PATH if PATH.is_file() else HERE.parent/"189-perturb"/"check.py"))
UNIT = 2**80
GRID = 2**128
N, C = 2**56, 2**48
END, DIFF = R(48707084490, 10**10), R(2, 10**10)
POSITION = R(13, 10**14)
FIRST = R(1, 10**10)


def read(name):
    src = HERE/(name+".csv")
    if not src.exists() and name in ("steps", "attempts", "nodes"):
        src = HERE.parent/("183-slips" if name == "nodes" else "156-persist")/src.name
    csv.field_size_limit(10**6)
    with src.open(newline="") as stream:
        return list(csv.DictReader(stream))


def same(row, keys, vals):
    for field, expected in zip(keys.split(), vals, strict=True):
        assert R(row[field]) == expected, (row.get("step"), row.get("test"), field, expected)


def verify_inputs():
    steps = [line for line in read("steps") if line["id"] == "2"]
    ref, = [r for r in read("attempts") if r["id"] == "2" and r["input"] == "exact"]
    assert ref["status"] == "permanent" and ref["Y128"] == steps[-1]["Y128"]
    assert list(range(1, 209)) == [int(r["step"]) for r in steps]
    vals = {r["test"]: (R(r["lower"]), R(r["upper"])) for r in read("nodes") if r["passed"] == "1"}
    assert R(5, 4)**21/factorial(21)+R(1, 2**55) < R(1, 2**54)
    for index in range(128):
        old = R(index, 2**52)
        assert old*(1+R(1, 2**54))+R(3, 2**55) <= R(index+1, 2**52) <= R(1, 2**42)
    return steps[:78], vals["slope"], vals["curvature"]


def certify(records, data, frequency, replay):
    chosen = [r for r in data if int(r["freq"]) == frequency]
    assert list(range(1, 79)) == [int(r["step"]) for r in chosen]
    state = [0]*161
    next_term = [0]*161
    if frequency:
        next_term[76] = next_term[84] = UNIT//32
    else:
        next_term[80] = UNIT//16
    norm, peak, acc = 0, 0, 0
    arrays = []
    for j, (record, trial) in enumerate(zip(records, chosen, strict=True), 1):
        w = AUDIT["rows"](record, 128)
        tangent = AUDIT["rows"](trial, 80)
        arrays.append((w, tangent))
        assert tangent[:2] == [state, next_term]
        state = [sum(row) for row in zip(*tangent)]
        next_term = [sum(k*v for k, v in enumerate(row)) for row in zip(*tangent)]
        residual = int(trial["integral"])
        assert residual >= 0
        if replay:
            assert AUDIT["residual"](w, tangent, True) == residual
            if j % 10 == 0:
                print("199 independent residual", frequency, j, flush=True)
        total = sum(abs(v) for a in tangent for v in a)
        peak = max(peak, total)
        source = R(residual, AUDIT["DENOM"])
        acc += source
        norm = ceil((norm+GRID*(source+R(21, 8)*POSITION*R(total, UNIT)))*AUDIT["weight"](record))
        same(trial, "Y128 total", (norm, total))
    error = R(5*norm, GRID)
    deriv = 596*error+168*POSITION*R(peak, UNIT)+26*acc
    return arrays, error, deriv


def size(a, spatial=False):
    # Time and spatial derivatives carry integer multipliers in units of 1/4.
    base = time = space = second = 0
    for j, row in enumerate(a):
        for mode, coeff in enumerate(row, -(len(row)//2)):
            k = abs(mode)
            x = abs(coeff)*(k if spatial else 1)
            base += x
            time += x*(64*j)
            space += x*k
            second += x*(k*k+128*j*k+4096*j*(j-1))
    q = UNIT*(4 if spatial else 1)
    return R(base, q), R(time, 4*q), R(space, 4*q), R(second, 16*q)


def reduce_time(a, sigma):
    p, d = sigma.numerator, sigma.denominator
    c, multiplier = a[-1][:], 1
    for row in a[-2::-1]:
        multiplier *= d
        c = [x*p+y*multiplier for x, y in zip(c, row, strict=True)]
    return c, multiplier*UNIT


def powers(theta):
    assert 0 <= theta < R(5, 4)
    x, y = 1, 0
    for j in range(20, 0, -1):
        x, y = 1-theta*y/j, theta*x/j
    a, b = int(x*N//1), int(y*N//1)
    out = [(N, 0)]
    for j in range(128):
        r, s = out[j]
        out.append(((a*r-b*s)//N, (b*r+a*s)//N))
    return out


def sample(profile, unit):
    values, q = profile
    k = len(values)//2
    re, im, dre, dim = N*values[k], 0, 0, 0
    for j in range(1, k+1):
        c, s = unit[j]
        even, odd = values[k+j]+values[k-j], values[k+j]-values[k-j]
        re += c*even
        im += s*odd
        dre -= j*s*even
        dim += j*c*odd
    return re, im, dre, dim, q*(N//C)


def products(w, z, t, left):
    base = powers((END-t)/4)
    u, v, rx, ix, q = sample(reduce_time(w, 16*(t-left)), base)
    a, b, _, _, r = sample(reduce_time(z, 16*(t-left)), base)
    # z carries a factored i. Negative coordinates must round down.
    u, v = u//q, v//q
    return u*(a//r)+v*((-b)//r), u*(ix//(4*q))+v*(rx//(4*q))


def budget(w, z, error, slab, span, end):
    def extended(a, e):
        return a[0]*(1+R(1, 2**42))+e+DIFF*a[2]+R(1, 2**47)
    rounding = extended(w, POSITION)*extended(z, error)-w[0]*z[0]
    derivative = w[0]*z[3]+2*(w[1]+w[2])*(z[1]+z[2])+w[3]*z[0]
    tail = DIFF*(w[0]+POSITION)*(z[0]+error) if end else 0
    return span*(rounding+derivative*slab**2/24)+tail


def integrate(arrays, error, freq, data):
    out = {}
    for m in (1, 16):
        rows = [r for r in data if int(r["freq"]) == freq and int(r["slabs"]) == m]
        assert [int(r["step"]) for r in rows] == list(range(1, 79))
        totals = [R(0)]*4
        for i, ((w, z), row) in enumerate(zip(arrays, rows, strict=True)):
            left = R(i, 16)
            span = min(R(1, 16), END-left)
            slab = span/m
            at = left+slab/2
            first = second = 0
            for _ in range(m):
                j, k = products(w, z, at, left)
                first, second = first+j, second+k
                at += slab
            mw = size(w)
            entries = (first*slab/C**2,
                       budget(mw, size(z), error, slab, span, i == 77),
                       second*slab/C**2,
                       budget(mw, size(w, True), FIRST, slab, span, i == 77))
            same(row, "signal error spatial spatial_error", entries)
            for j, value in enumerate(entries):
                totals[j] += value
        out[m] = totals
    return out


def limits(vals):
    entries = list(vals)
    return min(entries), max(entries)


def event(tangent, pos, space, s):
    values, q = reduce_time(tangent, 16*END-77)
    val = R(sum(values), q)
    dx = R(sum(-m*x for m, x in enumerate(values, -80)), 4*q)
    y = pos+DIFF*size(tangent)[1]
    e = space+DIFF*size(tangent, True)[1]
    im = val-y, val+y
    derivative = dx-e, dx+e
    assert s[0] > 0
    shift = limits(-u/a for a in s for u in im)
    return im, derivative, shift


def verify(replay, detail):
    steps, s, k = verify_inputs()
    observations = {name: read(name) for name in ["tangent", "quadrature", "slopes", "controls"]}
    assert [len(group) for group in observations.values()] == [156, 312, 40, 4]
    directions = {}
    for frequency in (0, 4):
        arrays, pos, deriv = certify(steps, observations["tangent"], frequency, replay)
        integral = integrate(arrays, pos, frequency, observations["quadrature"])
        directions[frequency] = event(arrays[-1][1], pos, deriv, s), integral

    for slabs in (1, 16):
        for moving in (0, 1):
            fields = []
            for f in (0, 4):
                (im, dx, direction), sums = directions[f]
                shift = direction if moving else (0, 0)
                response = limits(y+x*c for y in dx for x in shift for c in k)
                u, e1, v, e2 = sums[slabs]
                contribution = limits(-4*(a+b*x) for a in (u-e1, u+e1)
                                      for b in (v-e2, v+e2) for x in shift)
                fields.append((response, contribution))
                for test, pair in zip(["imag", "space", "X", "B", "I"],
                                      [im, dx, shift, response, contribution], strict=True):
                    obs, = [r for r in observations["slopes"]
                            if (int(r["freq"]), int(r["slabs"]), int(r["moving"]), r["test"])
                            == (f, slabs, moving, test)]
                    same(obs, "lower upper", pair)
            (A, C1), (B, D) = fields
            lo, hi = limits(a*d-b*c for a in A for b in B for c in C1 for d in D)
            row, = [r for r in observations["controls"]
                    if (int(r["slabs"]), int(r["moving"])) == (slabs, moving)]
            same(row, "lower upper nonzero forecast",
                 [lo, hi, int(not lo <= 0 <= hi), int(R(3, 2) < lo <= hi < R(7, 2))])
            if detail:
                print("199", slabs, moving, "determinant", float(lo), float(hi))
    print("199 verified", "full" if replay else "conditional on residuals")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--replay", action="store_true")
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    verify(args.replay, args.details)
