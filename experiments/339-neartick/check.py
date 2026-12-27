"""Rebuild bridge integrals with a positive expansion around t²+1."""
import argparse
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 1 << 160
DEN = 2**40


def read(filename, fields):
    with (BASE / filename).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == fields.split()
        return list(table)


def stored(val, low, high):
    assert 2*int(val)-1 <= 2_000_000*low <= 2_000_000*high < 2*int(val)+1


def ceiling(num, den):
    return (num+den-1)//den


def integrals(t):
    # With w=1/(1+t²), T[k] is the product of the binomial
    # coefficient magnitude, w^k and the integral of (1-s³)^k.
    w = 1/(1+t*t)
    assert 0 < w <= F(4, 5)
    a, b = w.numerator, w.denominator
    lower = upper = UNIT
    m0 = n0 = m3 = n3 = 0
    for k in range(257):
        m0 += lower
        n0 += upper
        m3 += lower//(3*k+4)
        n3 += ceiling(upper, 3*k+4)
        # T[k+1]/T[k]=(2k+1)/(2k+2) * (3k+3)/(3k+4) * w.
        num, den = 3*(2*k+1)*a, 2*(3*k+4)*b
        lower = lower*num//den
        upper = ceiling(upper*num, den)
    remainder = ceiling(5*4**257*UNIT, 5**257)
    root = isqrt(a*UNIT**2//b)
    assert b*root**2 <= a*UNIT**2 < b*(root+1)**2
    data = []
    for small, large in ((m0, n0), (m3, n3)):
        x = F(small*root, UNIT**2)
        y = F((large+remainder)*(root+1), UNIT**2)
        assert 0 <= y-x < F(1, 10**15) and x > 0
        data.append((x, y))
    (u, U), (v, V) = data
    assert (5*v+2*t*t*u)**2 <= 4*(1+t*t) <= (5*V+2*t*t*U)**2
    return u, U, v, V


def profile(t):
    u, U, v, V = integrals(t)
    c, C = (4+10*v)/5, (4+10*V)/5
    z, Z = 2*u/C, 2*U/c
    r, R = t*t*c*c, t*t*C*C
    assert 4 < 5*c <= 5*C < 8 and Z*Z*R < 4
    assert 4/(5*C)+2*v/C <= 1 <= 4/(5*c)+2*V/c

    # Primary answer here is the weighted variation less its
    # two multipliers. Compare with the integrated speed squared.
    f = 4*c/5+2*c*(v+t*t*u)-C*C/2-Z*R/2
    g = 4*C/5+2*C*(V+t*t*U)-c*c/2-z*r/2
    base, top = (c*c+z*r)/2, (C*C+Z*R)/2
    assert max(f, base) <= min(g, top)
    assert 0 <= g-f < F(1, 10**12) and 0 <= top-base < F(1, 10**12)
    assert 25*f > 32 and 8 < 25*(f-2/z) <= 25*(g-2/Z) < 32

    low = f/max(F(32, 25), 2/z)
    high = g/max(F(32, 25), 2/Z)
    return ((c, C), (z, Z), (f, g), (f-2/z, g-2/Z),
            (25*f/32, 25*g/32), (z*f/2, Z*g/2), (low, high), (r, R))


def verify_rows(failures, details):
    ts = [F(1, 2), F(5, 8), F(3, 4), F(7, 8), F(1), F(9, 8), F(5, 4),
          F(3, 2), F(2), F(4), F(8), F(16), F(32), F(64)]
    rows = read("bridges.csv", "t c6 z6 cost6 gap6 tall6 close6 ratio6")
    data = []
    for t, (point, *fields) in zip(ts, rows, strict=True):
        assert F(point) == t
        entry = profile(t)
        for item, interval in zip(fields, entry[:-1], strict=True):
            stored(item, *interval)
        data.append(entry)
    for i, a in enumerate(data):
        for b in data[i+1:]:
            assert all(a[k][0] > b[k][1] for k in (0, 1, 3, 5))
            assert all(a[k][1] < b[k][0] for k in (2, 7))
            # The secant on this pair of z values lies strictly
            # above the tangent at the left and below the one at right.
            assert 2*(b[2][0]-a[2][1]) > a[7][1]*(a[1][1]-b[1][0])
            assert 2*(b[2][1]-a[2][0]) < b[7][0]*(a[1][0]-b[1][1])
    lo, hi = data[-1][3]
    if not 32 < lo*100 <= hi*100 < 33:
        assert hi*100 <= 32 or lo*100 >= 33
        failures.append("tiny bridge")
    winners = [i for i, a in enumerate(data)
               if all(a[6][0] > b[6][1] for j, b in enumerate(data) if j != i)]
    assert len(winners) == 1
    best = winners[0]
    if ts[best] not in (1, F(7, 8)):
        failures.append("grid peak")
    if details:
        print("Largest tested ratio at t =", ts[best])
    return data[best][6][1]


def verify_crossing(grid_best, failures, details):
    rows = read("crossover.csv", "left right t6 cost6 ratio6")
    assert len(rows) == 1
    a, b, t6, f6, q6 = rows[0]
    left, right = F(int(a), DEN), F(int(b), DEN)
    assert F(1, 2) <= left < right <= 2 and DEN*(right-left) == 1
    x, y = profile(left), profile(right)
    assert 16*x[1][0] > 25 > 16*y[1][1]
    stored(t6, left, right)
    small, large = x[2][0], y[2][1]
    stored(f6, small, large)
    stored(q6, 25*small/32, 25*large/32)
    assert 32*grid_best < 25*small
    if not 8*left > 7 or not right < 1:
        assert right <= F(7, 8) or left >= 1
        failures.append("critical t")
    if not 135*32 < 2500*small <= 2500*large < 145*32:
        assert 2500*small >= 145*32 or 2500*large <= 135*32
        failures.append("critical ratio")
    if details:
        print("Critical t, cost, ratio in millionths", t6, f6, q6)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    failures = []
    best = verify_rows(failures, args.details)
    verify_crossing(best, failures, args.details)
    print("339 verified 14 bridges and the crossover. Misses", failures)
