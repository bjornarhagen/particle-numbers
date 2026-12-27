"""Check the saved cover or use --details for the independent replay and center tests."""
import argparse
import csv
import importlib.util
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE if (HERE/"steps.csv").exists() else HERE.parent/"395-oneleft"
T, X, M, P = 8192, 262144, 192, 18
G, ANG, MID, ROOT = 2**96, 2**120, 2**40, 2**48
S = 5*G
DER = 8*S*(2*T)**P
PI_LOW = F(3141592653589793238462643383279502884, 10**36)


def table(directory, name, header, count):
    with (directory/name).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        data = [tuple(map(int, row)) for row in reader]
    assert len(data) == count
    assert all(len(row) == len(header.split()) for row in data)
    return data


def verify_errors(steps, errors, misses):
    y, k = F(32, 2**60), F(3, 2**60)
    assert 3*(F(13, 8)+F(1, 256))**2-1 < 7
    assert 16*F(22, 7)*(F(5, 4)**2+1+F(7, 4)**2) < 32**2
    for n, (old, row) in enumerate(zip(steps, errors), 1):
        assert old[0] == row[0] == n
        assert old[7] == 1 and 256*old[8] < G
        assert min(old) >= 0 and min(row[1:10]) >= 0
        r = F(old[3]+old[4]+64*old[5], 64*S**3)
        assert row[1]-1 < (y+r)*G*9/8 <= row[1]
        y = F(row[1], G)
        assert row[2]-1 < (k+y+r/8)*G <= row[2]
        k = F(row[2], G)
        assert y < F(1, 256)
        if y >= F(1, 10**8) or k >= F(1, 10**7):
            misses.append(("error", n))


def verify_cuts(cuts, error):
    assert [pair[:2] for pair in cuts] == [(n, m) for n in (48, 160) for m in range(-M, M+1)]
    assert 64*sum(a for n, m, a, _ in cuts if n == 48) < -S
    assert 64*sum(a*(1-2*(m % 2)) for n, m, a, _ in cuts if n == 48) > S
    field = {m: a for n, m, a, _ in cuts if n == 160}
    real = [0]*(M+2)
    corr = [0]*(4*M+1)
    for m, x in field.items():
        real[abs(m-1)] -= x
        for j, y in field.items():
            corr[2*M+m-j] += x*y
    assert 32*(real[0]-sum(map(abs, real[1:]))) > S
    corr[2*M] -= S*S
    density = F(sum(x*x for x in corr), 4*S**4)
    density += F(sum(v*v for n, m, x, v in cuts if n == 160), 2*S**2)
    density += F(sum((m*x)**2 for m, x in field.items()), 128*S**2)
    bound = F(22, 7)*16*density
    slack = F(939, 1000)-bound-4*error**2
    assert slack > 0 and 16*bound*error**2 < slack**2


def tree(row, leaves):
    """Rebuild each parent from the prescribed lower and upper child covers."""
    n, y, _, time_weight, space_weight = row[:5]
    position = 0

    def join(i, j, l, r):
        nonlocal position
        assert i < j and l < r
        width_t = F((j-i)*time_weight, 2*T*S)
        width_x = F((r-l)*space_weight*11, 7*X*S)
        leaf = leaves[position]
        if leaf[:5] == (n, i, j, l, r):
            value = F(max(abs(leaf[5]), abs(leaf[6]))-1, MID)
            ok = value > F(y, G)+width_t+width_x
            assert leaf[7] == int(ok)
            assert ok or (j-i == 1 and r-l == 1)
            position += 1
            return (j-i)*(r-l)
        if j-i > 1 and (width_t > width_x or r-l == 1):
            mid = (i+j)//2
            area = join(i, mid, l, r)+join(mid, j, l, r)
        else:
            assert r-l > 1
            mid = (l+r)//2
            area = join(i, j, l, mid)+join(i, j, mid, r)
        assert area == (j-i)*(r-l)
        return area

    assert join(0, T, 0, X) == T*X
    assert position == len(leaves) == row[8]
    assert sum(not leaf[7] for leaf in leaves) == row[9]
    assert sum((j-i)*(r-l) for _, i, j, l, r, *_ in leaves) == T*X


def verify_hull(errors, boxes, misses):
    remaining = [row for row in boxes if row[-1] == 0]
    if len(boxes) >= 50000:
        misses.append("leaf count")
    root0, root1 = errors[0][-2:]
    assert root1-root0 in (0, 1) and 0 < root0 <= root1 < 6*ROOT
    assert all(row[-2:] == (0, 0) for row in errors[1:])
    if not remaining:
        assert all(row[10:15] == (0,)*5 for row in errors)
        misses.append("empty hull")
        return
    left = min((n-1)*T+i for n, i, *_ in remaining)
    right = max((n-1)*T+j for n, _, j, *_ in remaining)
    edge = max(row[4] for row in remaining)
    if edge >= X:
        misses.append("spatial chart")
    delta = F(22, 7)*8*edge/X
    if left <= 0 or right >= 48*T or 4*(right-left) >= T or 1024*delta >= 1:
        misses.append("hull size")
    if not (left*ROOT <= 8*T*root0 and 8*T*root1 <= right*ROOT):
        misses.append("root outside hull")
    tests = []
    for n, y, k, _, _, d, c, h, _, _, start, stop, width, dt, dx, *_ in errors:
        low, high = max((n-1)*T, left), min(n*T, right)
        if low >= high:
            assert (start, stop, width, dt, dx) == (0,)*5
            continue
        assert (start, stop, width) == (low-(n-1)*T, high-(n-1)*T, edge)
        half_time = F(high-low, 16*T)
        tt, tx, xx = F(64*d, S), F(c, S), F(h, 64*S)
        x_error = F(k, G)+delta*xx
        t_error = F(4*k+y, 4*G)+delta*tx
        tests.append((-F(dt, DER)-t_error-half_time*tt,
                      F(dx, DER)-x_error-half_time*tx, x_error, t_error, F(y, G)))
    p, q, a, b, e = [fun(col) for fun, col in zip((min, min, max, max, max), zip(*tests))]
    if 100*p <= 1 or 5*q <= 1:
        misses.append("derivative forecast")
    margin = p*q-a*b
    if min(margin, p, q) <= 0:
        misses.append("determinant")
    else:
        if 2*e*(q+a) >= margin*(F(1, 10**10)-F(root1-root0, ROOT)):
            misses.append("time interval")
        if 2*e*(p+b)*10**10 >= margin:
            misses.append("position interval")
        return p, q, a, b, e, margin, e*(q+a)/margin, e*(p+b)/margin


def math_checks():
    def atan_bounds(q):
        low = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(80))
        return low, low+F(1, 161*q**161)

    pi0, pi1 = (4*(a+b) for a, b in zip(atan_bounds(2), atan_bounds(3)))
    assert PI_LOW < pi0 < pi1 < PI_LOW+F(1, 10**36)
    error = F(1, 10**36)+F(1, ANG)
    assert error < F(3, 10**36)
    error += F(160*81, ANG)+F(4**81, factorial(81))
    assert error < F(1, 2**100)
    first = F(1, 2**100)
    error = first
    for _ in range(1, M):
        error = (1+first)*error+first+F(2, ANG)
    assert error < F(1, 2**90)
    assert 2*(P+1)*(2*M+1) < 1 << 15


@lru_cache(maxsize=384)
def phases(index):
    """Use the exponential series for the first harmonic, then multiply."""
    beta = (PI_LOW*index*ANG)//(2*X)
    u, v = ANG, 0
    real, imag = u, v
    for j in range(1, 81):
        u, v = (-v*beta)//(j*ANG), (u*beta)//(j*ANG)
        real += u
        imag += v
    out = []
    x, y = ANG, 0
    for _ in range(M):
        x, y = (real*x-imag*y)//ANG, (real*y+imag*x)//ANG
        out.append((x, y))
    return out


def centers(w, leaves):
    @lru_cache(maxsize=128)
    def at_time(tick):
        values = w[-1][:]
        scale = 1
        for row in reversed(w[:-1]):
            scale *= 2*T
            values = [tick*x+scale*y for x, y in zip(values, row)]
        return values

    denominator = S*ANG*(2*T)**P
    allowance = denominator//MID - denominator//2**75
    for _, i, j, l, r, re, im, _ in leaves:
        row = at_time(i+j)
        x, y = row[M]*ANG, 0
        for m, (c, s) in enumerate(phases(l+r), 1):
            x += (row[M+m]+row[M-m])*c
            y += (row[M+m]-row[M-m])*s
        assert abs(re*(denominator//MID)-x) <= allowance
        assert abs(im*(denominator//MID)-y) <= allowance
    at_time.cache_clear()


def on_axis(w, tau):
    """Real value and derivative in time, imaginary derivative in space."""
    value = dt = dx = F(0)
    for layer in reversed(w):
        dt = dt*tau + value
        value = value*tau + sum(layer)
        dx = dx*tau + sum(m*x for m, x in enumerate(layer, -M))
    return value/S, dt*8/S, dx/(8*S)


def coefficients(w, row):
    assert len(w) == P+1 and all(len(layer) == 2*M+1 for layer in w)
    sums = [0]*5
    for m, column in enumerate(zip(*w), -M):
        for a, x in enumerate(column):
            assert type(x) is int and abs(x) <= 2*S
            for index, factor in enumerate((a, abs(m), a*(a-1), abs(m)*a, m*m)):
                sums[index] += abs(x)*factor
    assert tuple(sums) == row[3:8]
    start, stop = row[10:12]
    if start < stop:
        _, dt, dx = on_axis(w, F(start+stop, 2*T))
        assert (dt*DER, dx*DER) == row[13:15]


def replay(steps, cuts, errors, groups):
    spec = importlib.util.spec_from_file_location("certified_395", SOURCE/"series.py")
    data = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(data)
    field, speed = data.launch()
    checks = {tick: None for tick in errors[0][-2:]}
    count = 0
    for n, (w, _, _) in enumerate(data.steps(), 1):
        coefficients(w, errors[n-1])
        assert w[:2] == [field, speed]
        assert sum(abs(x) for layer in w[1:] for x in layer) == steps[n-1][2]
        centers(w, groups[n-1])
        field, speed = [], []
        for column in zip(*w):
            a, b = 0, 0
            for entry in reversed(column):
                b += a
                a += entry
            field.append(a)
            speed.append(b)
        if n in (48, 160):
            assert [(a, 8*b) for a, b in zip(field, speed)] == [
                (x, v) for index, _, x, v in cuts if index == n]
        for tick in checks:
            if (n-1)*ROOT < tick*8 <= n*ROOT:
                checks[tick] = on_axis(w, F(8*tick, ROOT)-(n-1))[0]
        count = n
        if n % 20 == 0:
            print("399 audited all rectangles through step", n, flush=True)
    assert count == 160
    lo, hi = errors[0][-2:]
    if hi == lo:
        assert checks[lo] == 0
    else:
        assert checks[lo] > 0 > checks[hi]


def report(errors, bounds):
    """Use integer floor and ceiling for the printed decimal bounds."""
    scale = 10**24

    def lower(x):
        return (scale*x)//1

    def upper(x):
        return -lower(-x)

    p, q, a, b, e, margin, dt, dx = bounds
    lo, hi = errors[0][-2:]
    print("All of the following bounds use units of 10^-24")
    print("lower p, q and determinant magnitude", lower(p), lower(q), lower(margin))
    print("upper a, b' and Y0", upper(a), upper(b), upper(e))
    print("upper time and position allowances", upper(dt), upper(dx))
    print("full time interval", lower(F(lo, ROOT)-dt), upper(F(hi, ROOT)+dt))
    print("upper time width", upper(F(hi-lo, ROOT)+2*dt))
    print("upper absolute position", upper(dx))
    print("upper y, k through time 20",
          *(upper(F(max(row[i] for row in errors), G)) for i in (1, 2)))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--details", action="store_true")
    details = p.parse_args().details
    math_checks()
    steps = table(SOURCE, "steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", 160)
    cuts = table(SOURCE, "endpoint.csv", "n m field velocity", 770)
    errors = table(HERE, "errors.csv",
                   "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48", 160)
    boxes = table(HERE, "boxes.csv", "n i j l r real40 imag40 clear", sum(r[8] for r in errors))
    misses = []
    verify_errors(steps, errors, misses)
    verify_cuts(cuts, F(errors[-1][1], G))
    groups = []
    offset = 0
    for row in errors:
        leaves = boxes[offset:offset+row[8]]
        tree(row, leaves)
        groups.append(leaves)
        offset += len(leaves)
    assert offset == len(boxes)
    bounds = verify_hull(errors, boxes, misses)
    if details:
        replay(steps, cuts, errors, groups)
        print("399 verified replay, derivatives, cover, all center values and the root bracket.")
        if not misses and bounds:
            report(errors, bounds)
    else:
        print("399 checked tables and cover. Full replay requires --details.")
    print("misses", misses)


if __name__ == "__main__":
    main()
