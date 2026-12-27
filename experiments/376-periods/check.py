"""Audit repeated-cell rates by directed bisection and indices by quadratic signs."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 10**21


def grid():
    for y, z, rho, t in product(range(-2, 3), repeat=4):
        assert y*y*rho*rho+4*y*rho*z+z*z == (z+2*y*rho)**2-3*y*y*rho*rho
        x = 2-y-z
        h, d = F(2-x, 2), F(z-y, 2)
        t2 = 3*d*d-2*h*t
        for s in (-1, 1):
            f2 = s*(x-rho)
            assert 2*s*(x-rho) == 2*f2 and -3*s*f2 == -3*(x-rho)
            assert 3*h-h == 2*h and -3*h*h+3*s*s*y*z == -3*d*d
            assert -3*h*(h-t)+3*y*z == h*t-t2 and s*h-s*(h-t) == s*t
            assert 3*h*h-2*h*t-t2 == 3*y*z
        square = y*y+z*(z-y)
        assert h*h+3*d*d == square and square-h*h == F(3*(z-y)**2, 4)
        assert (2*y-z)**2-square == 3*y*(y-z)
        assert (2*z-y)**2-square == 3*z*(z-y)
        assert x*x-x*y+y*y-square == (x-z)*(x+z-y)
        w2 = F(2*t, 5)
        assert (2*t+3)*2 == 5*(2*w2+F(6, 5))
        assert 25*((w2+F(6, 5))*w2-4*F(2, 5)*w2) == (2*t+3)**2-(9+16*t)
        assert (2*t+3)**2-(9+16*t) == 4*t*(t-1)
    assert 18 < 8**2 and 64*4*18 < (8**2+18-13)**2


def radical(bound, index):
    assert bound > 0
    scale = 10**30
    x = bound*scale**2
    lo, hi = 0, scale
    while hi*hi <= x:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*mid <= x:
            lo = mid
        else:
            hi = mid
    assert lo*lo <= x < hi*hi
    return F(hi if index and lo*lo < x else lo, scale)


def pair(f):
    return f(0, 1), f(1, 0)


def spatial():
    k2 = [F(k*k, 2**60) for k in (151566170, 151566898)]
    delta = [F(1, 10**7), F(1, 10**6)]
    a = pair(lambda i, j: 2*k2[i])
    b = pair(lambda i, j: 1-(k2[j]+delta[j]/2))
    c = pair(lambda i, j: 1+delta[i]/2-k2[j])
    assert 0 < a[0] < a[1] < b[0] and 0 < delta[0] < delta[1]

    def radical_pair(p, q):
        return pair(lambda i, j: radical(p[i]**2+q[i]**2-p[j]*q[j], i))

    ab = radical_pair(a, b)
    ac = radical_pair(a, c)
    bc = radical_pair(b, c)
    ya = pair(lambda i, j: 3*delta[i]**2/(4*bc[j]+2*(b[j]+c[j])))
    yb = pair(lambda i, j: ac[i]-(a[j]+c[j])/2)
    yc = pair(lambda i, j: ab[i]-(a[j]+b[j])/2)
    gap = pair(lambda i, j: delta[i]*((b[i]+c[i]-a[j])/(ab[j]+ac[j])-F(1, 2)))
    return ya, yb, yc, gap


def temporal(magnitudes, gamma):
    radicals, result = [], []
    for y in magnitudes[:3]:
        d = pair(lambda i, j: radical(gamma**2+4*y[i], i))
        radicals.append(d)
        result.append(pair(lambda i, j: 2*y[i]/(d[j]+gamma)))
    gap = pair(lambda i, j: 2*magnitudes[3][i]/(radicals[1][j]+radicals[2][j]))
    return (*result, gap)


def read(name, labels, count):
    with (BASE/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == labels.split()
        rows = [tuple(map(int, r)) for r in reader]
    assert len(rows) == count
    return rows


def time_bounds(gap, lower, upper):
    assert 0 < lower < upper
    total = F(0)
    for j in range(1, 513):
        total += F(1, j*2**j)
        if j < 180:
            continue
        top = total+F(1, (j+1)*2**j)
        assert top-total < F(1, 2**160)
        if (lower*gap[1] < total and (lower+1)*gap[1] > top
                and (upper-1)*gap[0] < total and upper*gap[0] > top):
            return
    raise AssertionError("Unverified doubling time")


def verify_bands(misses, details):
    labels = ("i ya_lo21 ya_hi21 yb_lo21 yb_hi21 yc_lo21 yc_hi21 gap_lo21 gap_hi21 "
              "la_lo21 la_hi21 lb_lo21 lb_hi21 lc_lo21 lc_hi21 rate_gap_lo21 rate_gap_hi21 "
              "time_lo time_hi")
    rows = read("bands.csv", labels, 13)
    magnitudes = spatial()
    for i, row in enumerate(rows, -6):
        assert len(row) == 19 and row[0] == i
        rates = temporal(magnitudes, F(2)**i)
        for k, (lo, hi) in enumerate(magnitudes+rates):
            saved = row[1+2*k]
            top = row[2+2*k]
            assert 0 < saved < top and 0 < lo < hi
            assert saved <= lo*SCALE < saved+1 and top-1 < hi*SCALE <= top
        time_bounds(rates[-1], *row[-2:])
        if row[12] <= row[13] or row[14] <= row[11]:
            misses.append(("no overlap", i))
        if details:
            print("damping exponent", i, "doubling time", *row[-2:])
    if rows[0][2]*10**13 >= 4*SCALE:
        misses.append("slow magnitude")
    if rows[0][7] <= 10**5*rows[0][2]:
        misses.append("gap ratio")
    for a, b in zip(rows, rows[1:]):
        for j in (0, 1):
            if a[17+j] >= b[17+j]:
                misses.append(("time ordering", b[0], j))
    if rows[5][17] <= 1_900_000 or rows[5][18] >= 21_000_000:
        misses.append("half damping")


def quadratic(x, value):
    return 25*value**2+10*(2*x+3)*value+4*x*(x-1)


def winners(m):
    left = max((k for k in range(1, m) if 16*k*k < 7*m*m), default=0)
    if not left or left == m-1:
        return [left or 1]
    right = left+1
    x, y = F(left*left, m*m), F(right*right, m*m)
    # At the positive root for x, the quadratic for y has the sign of z-cut.
    cut = (1-x-y)/5
    if cut <= 0 or quadratic(x, cut) < 0:
        return [left]
    if quadratic(x, cut) > 0:
        return [right]
    return [left, right]


def verify_counts(misses, details):
    header = "m negative zero uniform_neg uniform_zero first winners order size12 alternating"
    rows = read("counts.csv", header, 64)
    for m, row in enumerate(rows, 1):
        assert row[:5] == (m, 2*m-1, 2, 2*m-2, 3)
        if m == 1:
            assert row[5:] == (0,)*5
            continue
        first, count, order, value, flag = row[5:]
        best = winners(m)
        assert first == best[0] and count == len(best)
        assert order == next(i for i in range(1, m+1) if i*first % m == 0)
        assert flag == any(2*k == m for k in best)
        assert flag == (m == 2)
        if m == 6:
            assert first == 4 and order == 3
        x = F(first**2, m**2)
        assert value > 0 and quadratic(x, F(value, 10**12)) <= 0
        assert quadratic(x, F(value+1, 10**12)) > 0
        if count != 1:
            misses.append(("tie", m))
        if not (4*first-2)**2 < 7*m*m < (4*first+2)**2:
            misses.append(("nearest", m))
        if m in range(3, 31, 3) and order != 3:
            misses.append(("order", m))
        if details:
            print("cells", m, "winning indices", best, "order", order)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    grid()
    misses = []
    verify_bands(misses, details)
    verify_counts(misses, details)
    print("376 checked 13 rate rows, 64 cell counts and polynomial identities.")
    print("misses", misses)


if __name__ == "__main__":
    main()
