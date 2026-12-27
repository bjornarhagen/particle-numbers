"""Audit the half-weight late zero. Add --details for all polynomial and center checks."""
import argparse
import csv
import hashlib
import importlib.util
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
G = 1 << 96
X, AXIS, STEP = 1 << 18, 1 << 48, 1 << 13
S = 5*G
DER = 8*S*(2*STEP)**18
SCALE = 10**18
N = 320


def source(name, study, original=None):
    local = ROOT/name
    return local if local.is_file() else ROOT.parent/study/(original or name)


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cover = load_module(source("check399.py", "399-singlezero", "check.py"), "audit_399")
series = load_module(source("series.py", "395-oneleft"), "waves_395")


def read(path, header, count=None, digest=None):
    if digest:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    with path.open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split(",")
        entries = [tuple(map(int, line)) for line in reader]
    assert all(len(row) == header.count(",")+1 for row in entries)
    assert count is None or len(entries) == count
    return entries


def inputs():
    cut = read(source("handoff.csv", "440-midpoint"), "case,m,field,step_velocity", 385,
               "5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4")
    assert all(r[0] == 0 and r[1] == m for m, r in enumerate(cut, -192))
    steps = read(source("steps.csv", "443-equal"),
                 "n,b,v,e0,e1,e2,j,d2,peak,cap,complete96,finite96,k96,fit24,transfer24,slack24",
                 352, "327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b")
    assert all(i == row[0] for i, row in enumerate(steps, 1))
    errors = read(ROOT/"errors.csv",
                  "n,y96,k96,b,a,d,c,h,leaves,unresolved,start,stop,edge,dt,dx,lo48,hi48", N)
    assert [r[0] for r in errors] == list(range(1, N+1))
    leaves = read(ROOT/"boxes.csv", "n,i,j,l,r,real40,imag40,clear", sum(r[8] for r in errors))
    return cut, steps[:N], errors, leaves


def verify_constants():
    assert (series.S, series.P, series.M) == (S, 18, 192)
    assert (cover.G, cover.S, cover.P, cover.M, cover.MID) == (G, S, 18, 192, 1 << 40)
    assert (cover.T, cover.X, cover.ROOT, cover.DER) == (STEP, X, AXIS, DER)
    series.check_packing()
    # Integrate the geometric series up to 1/2 to bound log(2).
    base = sum(F(1, i*2**i) for i in range(1, 25))
    log2 = base+F(1, 25*2**24)
    rate = F(46645, 100000)
    assert log2 < F(694, 1000) and 4*log2 < 6*rate
    assert 51*log2 < F(71, 2) == F(120+28-6, 4)
    assert 5*7 < 4*16 and 17*153 < 7*400 and 9*10**17+1 < 10**18
    assert 3*F(6, 5)**2 < 8 and F(17, 16) < 8
    assert 16 < 30*(rate+F(1, 4))
    assert F(3, 10**18)+F(1, 10**17) < F(2, 10**17)
    assert 3*65**2 < (12*16+17)*64
    assert (10+10**12)*10000 < 9*(1 << 51)
    assert (10+10**14)*1000 < 45*(1 << 51)


def verify_steps(steps, errors, boxes):
    denom = 64*S**3
    last = (2*G+10**17-1)//10**17
    assert (last-1)*10**17 < 2*G <= last*10**17
    groups = []
    cursor = 0
    for old, row in zip(steps, errors):
        n, y, k = row[:3]
        assert 0 < old[9] <= 2*S and 0 < old[10] <= old[11] == y and 32*y < G
        assert all(x >= 0 for x in old[3:7])
        right = 12*y*denom+(old[3]+old[4]+64*old[5])*G
        assert 8*(k-last-1)*denom < right <= 8*(k-last)*denom
        assert k > 0 and min(row[3:10]) >= 0 and row[8] > 0
        assert n == 1 or row[15:] == (0, 0)
        last = k
        group = boxes[cursor:cursor+row[8]]
        cover.tree(row, group)
        groups.append(group)
        cursor += row[8]
    assert cursor == len(boxes)
    return groups


def floor_minus_sqrt(r, squared):
    # Take the floor of 10^18 times (r - sqrt(squared)) without early rounding.
    value = SCALE*r
    rad = SCALE**2*squared
    digit = value//1-isqrt(rad//1)
    if (value-digit)**2 < rad:
        digit -= 1
    assert value >= digit and (value-digit)**2 >= rad
    assert value < digit+1 or (value-digit-1)**2 < rad
    return digit


def report(p, q, a, b, y, k, inv_t, inv_x, ticks):
    def up(r):
        return -(-SCALE*r//1)

    print("449 directed bounds in 10^-18")
    print("Lower p q determinant", p*SCALE//1, q*SCALE//1, (p*q-a*b)*SCALE//1)
    print("Upper alpha beta y k", up(a), up(b), up(y), up(k))
    print("Lower sigma", isqrt(SCALE**2//max(inv_t, inv_x)))
    if ticks[0]:
        left, right = (F(t, AXIS) for t in ticks)
        dt2, dx2 = y**2*inv_t, y**2*inv_x
        print("Time interval", floor_minus_sqrt(left, dt2), -floor_minus_sqrt(-right, dt2))
        print("Upper time and position allowances",
              -floor_minus_sqrt(F(0), dt2), -floor_minus_sqrt(F(0), dx2))
        print("Upper time width", -floor_minus_sqrt(left-right, 4*dt2))


def verify_region(errors, boxes, verbose):
    misses = []

    def require(condition, label):
        if not condition:
            misses.append(label)
        return condition

    require(len(boxes) < 75000, "total leaves")
    ticks = errors[0][15:]
    if require(ticks != (0, 0), "axis signs"):
        assert 28*AXIS < ticks[0] <= ticks[1] < 32*AXIS
        assert ticks[1]-ticks[0] in (0, 1)
    cells = [r for r in boxes if r[-1] == 0]
    if not require(cells, "nonempty hull"):
        assert all(not any(r[10:15]) for r in errors)
        return misses

    left = min((r[0]-1)*STEP+r[1] for r in cells)
    right = max((r[0]-1)*STEP+r[2] for r in cells)
    edge = max(r[4] for r in cells)
    rho = F(8*22*edge, 7*X)
    require(0 < edge < X and 224*STEP < left < right < 256*STEP, "late chart")
    require(4*(right-left) < STEP, "time span")
    require(1024*rho < 1, "spatial extent")
    scale = AXIS//(8*STEP)
    require(left*scale <= ticks[0] <= ticks[1] <= right*scale, "root inclusion")
    slopes, cross, values = [], [], []
    for r in errors:
        offset = (r[0]-1)*STEP
        start, stop = max(left, offset)-offset, min(right, offset+STEP)-offset
        if stop <= start:
            assert not any(r[10:15])
            continue
        assert r[10:13] == (start, stop, edge)
        duration = F(stop-start, 8*STEP)
        tt, tx, xx = F(64*r[5], S), F(r[6], S), F(r[7], 64*S)
        lower = -F(r[13], DER)-tt*duration/2-tx*rho
        second = F(r[14], DER)-tx*duration/2-xx*rho
        slopes.append((lower, second))
        cross.append((xx*rho, tx*rho))
        values.append((r[1], r[2]))
    p, q = map(min, zip(*slopes))
    a, b = map(max, zip(*cross))
    y, k = (F(max(column), G) for column in zip(*values))
    require(20*p > 1, "first axial bound")
    require(10*q > 3, "second axial bound")
    det = p*q-a*b
    if not require(p > 0 and q > 0 and det > 0, "inverse"):
        return misses
    time_sq = (q/det)**2+(a/det)**2
    space_sq = (b/det)**2+(p/det)**2
    if verbose:
        report(p, q, a, b, y, k, time_sq, space_sq, ticks)
    if ticks[0]:
        interval = F(ticks[1]-ticks[0], AXIS)
        extra = (F(1, 100000)-interval)/2
        require(extra > 0 and y**2*time_sq < extra**2, "time width")
        require(y**2*space_sq < F(1, 200000)**2, "position width")
    require(F(9, 200)**2*max(time_sq, space_sq) < 1, "sigma")
    for test in (0, 10**12, 10**14):
        allowance = k+y/4
        if test:
            allowance += F(test+10, 1 << 51)
        require(all(allowance**2*norm < 1 for norm in (time_sq, space_sq)),
                ("transversality", test))
    return misses


def replay(cut, steps, errors, groups):
    cover.math_checks()
    field, speed = (list(column) for column in zip(*(row[2:] for row in cut)))
    lo, hi = errors[0][15:]
    left, right = 28*AXIS, 32*AXIS
    targets = {left, right}
    if lo:
        targets.update((lo, hi))
    observed = {}
    for n, row in enumerate(errors, 1):
        proposal = series.propose(field, speed)[0]
        assert proposal[0] == field and proposal[1] == speed
        assert sum(abs(x) for layer in proposal[1:] for x in layer) == steps[n-1][2]
        field, speed = [], []
        for column in zip(*proposal):
            value = derivative = 0
            for item in reversed(column):
                derivative += value
                value += item
            field.append(value)
            speed.append(derivative)
        # Mode -192 has positive sign. Alternate signs for the half-ring translation.
        for layer in proposal:
            layer[1::2] = [-x for x in layer[1::2]]
        cover.coefficients(proposal, row)
        cover.centers(proposal, groups[n-1])
        for moment in targets:
            tau = F(moment*8, AXIS)-n+1
            if 0 < tau <= 1:
                observed[moment] = cover.on_axis(proposal, tau)[0]
        if n % 20 == 0:
            print("449 checked every leaf through step", n, flush=True)
        del proposal
    assert set(observed) == targets
    assert (observed[left] > 0 > observed[right]) == bool(lo)
    if lo:
        if hi == lo:
            assert observed[lo] == 0
        else:
            assert observed[lo] > 0 > observed[hi]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    detailed = parser.parse_args().details
    verify_constants()
    cut, steps, errors, boxes = inputs()
    groups = verify_steps(steps, errors, boxes)
    misses = verify_region(errors, boxes, detailed)
    if detailed:
        replay(cut, steps, errors, groups)
    else:
        print("Use --details to regenerate the polynomials and check centers and derivatives.")
    print("449 verified", len(errors), "steps,", len(boxes), "leaves,",
          sum(1-row[7] for row in boxes), "unresolved cells.")
    print("449 misses", misses)


if __name__ == "__main__":
    main()
