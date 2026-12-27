"""Audit the energy threshold by a trigonometric sign and rational path bounds."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT = 10**9
DELTA = F(1, 10**6)
DENOM = 10**60


def read(name, columns):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        return [tuple(map(int, row)) for row in rows]


def root(n, d=1):
    x = F(n, d)
    s = isqrt((x.numerator*DENOM**2)//x.denominator)
    a, b = F(s, DENOM), F(s+1, DENOM)
    assert a*a <= x < b*b
    return a, b


def pi():
    lower = 4*sum(F((-1)**j, (2*j+1)*d**(2*j+1))
                  for j in range(100) for d in (2, 3))
    return lower, lower+F(1, 2**198)


PI = pi()
RT = root(2)


def phase_sign(i, r):
    k = F(i, 2**30)
    assert F(1, 8) <= k <= F(77, 500)
    z = ((8*k-1)*PI[0]-r*DELTA)/2
    # Limit denominator before powering. Allow argument and Taylor
    # errors separately for both functions using their Lipschitz bound.
    x = F((z*10**56)//1, 10**56)
    assert abs(x) < F(1, 2)
    pad = F(1, 10**56)+(PI[1]-PI[0])+F(1, 2**48*factorial(48))
    assert pad < F(1, 2**150)
    sine = sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(24))
    cosine = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(24))
    assert cosine > pad
    a, b = root(2*k*k, 1-3*k*k)
    if sine+pad < a*(cosine-pad):
        return -1
    assert sine-pad > b*(cosine+pad)
    return 1


def rounded(a, b, answer, lower):
    assert a <= b
    if lower:
        assert answer <= a*UNIT <= b*UNIT < answer+1
    else:
        assert answer-1 < a*UNIT <= b*UNIT <= answer


def audit_threshold(row, target):
    r, i, j, a, e = row
    assert r == target and i+1 == j
    assert phase_sign(i, r) == -1 and phase_sign(j, r) == 1
    lower = r < 0
    k = F(i if lower else j, 2**30)
    rounded(*root(2*k*k), a, lower)
    bulk = 2*(1-(1-k*k)**2)
    soliton = root(8*(1-3*k*k), 9)
    shift = (-15 if lower else 7)*DELTA
    enclosure = [bulk*p+s+shift for p, s in zip(PI, soliton, strict=True)]
    rounded(*enclosure, e, lower)


def estimate(t, m, low):
    # For each exact endpoint expression enclose both directions.
    c, b = (1, 1-DELTA) if low else (1+DELTA, F(1))
    g = (b-t)*(3-b*b-b*t-t*t)/3
    a, d = sorted(v*g for v in RT)
    f, h = sorted(v*(1-c*t) for v in RT)
    x = (m*PI[0])**2*t/(4*PI[1]*t+h)
    y = (m*PI[1])**2*t/(4*PI[0]*t+f)
    return (a, d), (x, y)


def audit_path(rows):
    assert len(rows) == 1024
    for index, (i, sample, bound) in enumerate(rows):
        assert i == index
        t, s = F(i, 1024), F(i+1, 1024)
        r, a = estimate(t, 1, True)
        rounded(r[0]+a[0], r[1]+a[1], sample, True)
        p, _ = estimate(t, 1, False)
        _, q = estimate(s, 1, False)
        rounded(p[0]+q[0], p[1]+q[1], bound, False)
        assert sample <= bound
    return max(r[1] for r in rows), max(r[2] for r in rows)


def challenge(low, high):
    a, e = (F(x, UNIT) for x in low[-2:])
    assert a > F(1, 10000)
    assert 16*high[-2]**2 < 15*UNIT**2
    for m in (1, -1, 7, -7):
        t = F(1, 10000)
        radial, rotation = estimate(t, m, True)
        assert radial[0]+rotation[0] > F(939, 1000)
        radial, rotation = estimate(t, m, False)
        assert radial[1]+rotation[1] < e
    for m in (1, 2):
        w = F(m*m, 16)
        cost = tuple(2*p*w*(2-w) for p in PI)
        if m == 1:
            assert cost[1] < e
        else:
            assert cost[0] > F(5, 4)


def margins():
    p, q = PI
    r, s = RT
    assert F(314, 100) < p < q < F(22, 7)
    assert 5*p > 15 and (1-5/(8*p)) > F(4, 5)
    assert F(89, 100)**2 < F(4, 5) and F(94, 100)**2 < F(89, 100)
    lower = r*F(94, 100)*(1-F(94, 100)**2/3)
    assert lower > F(187, 200)
    assert lower + (p*F(89, 50)-2)/8 > F(5, 4)
    for t, n, target in [(F(7, 10), 4, 2), (F(31, 5), 16, 476), (2, 6, 7)]:
        value = 1
        for j in range(n, 0, -1):
            value = 1+t*value/F(j)
        assert value > target
    assert 7**8 > 4000005
    assert root(2000)[1]/32 + F(7, 2)*root(200, 87)[1] < 8
    assert F(95, 96)*root(928, 1000)[0] > F(95, 100)
    assert 2*s*(F(124, 19)+F(35, 16)) < 25
    assert (8-root(200, 96)[1])*F(77, 500) > root(960, 959)[1]
    # Derivative margins for the phase equation and q,E₀ comparison.
    assert 5 - F(6, 5)/F(959, 1000) > 3
    assert q*s*(1/root(96, 100)[0]+3/root(87, 100)[0])/F(48, 10) < 5
    assert 8*p - 2*s/(root(928, 1000)[0]*F(97, 100)) > 20
    assert 8*q*F(77, 500) < 4 and 8*p*F(97, 100) > 2*s/root(928, 1000)[0]
    assert (F(13, 2)+q*root(200, 15)[1]) < 8*p
    assert F(13, 4)*(F(10, 9)-F(10, 11)) < F(67, 100)
    assert 2*r*p*F(8, 9)*F(3, 16) > F(14, 10)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    low, high = read("bounds.csv", "phase_millionths k_left30 k_right30 radius9 energy9")
    margins()
    audit_threshold(low, -5)
    audit_threshold(high, 10)
    challenge(low, high)
    x, y = audit_path(read("path.csv", "interval sample_lower9 energy_upper9"))
    u, v = low[-2:]
    w, z = high[-2:]
    assert u < w and v < z and x <= y
    misses = [name for name, a, b, c, d in [
        ("radius", 190000000, u, w, 210000000),
        ("energy", 1150000000, v, z, 1170000000),
        ("path lower", 1210000000, x, x, 1220000000),
        ("path upper", 1210000000, y, y, 1220000000)]
        if a >= b or c >= d]
    if w-u >= 2000:
        misses.append("radius width")
    if z-v >= 30000:
        misses.append("energy width")
    if y >= 1250000000:
        misses.append("ceiling")
    if details:
        print("minimum", u, w, "energy", v, z, "path peak", x, y, "in billionths")
    print("355 checked two threshold brackets, 1024 path intervals and controls. Misses", misses)


if __name__ == "__main__":
    main()
