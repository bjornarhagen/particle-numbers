"""Audit the angle test by independent identities and direct cosine intervals."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, floor
from pathlib import Path


ROOT = Path(__file__).resolve().parent
GRID = 10**12


def identities():
    vals = range(1, 6)
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]

    def skew(x, y):
        return sum(x[j]*y[j+2]-y[j]*x[j+2] for j in (0, 1))

    for iw, g, mass, v in product(vals, repeat=4):
        # Images of the four coordinate vectors in the order a, b, s, b'.
        images = [(0, 0, -mass, 0), (g, 0, 0, v), (iw, 0, 0, -g), (0, 1, 0, 0)]
        assert sum(images[i][i] for i in range(4)) == 0
        for i, j in product(range(4), repeat=2):
            assert skew(images[i], basis[j]) == skew(images[j], basis[i])
    for x, trace, mid in product(vals, repeat=3):
        z = 2-x-Q(1, x)
        normalized = z*z+(trace-4)*z+mid+2-2*trace
        assert x*x*normalized == x**4+1+mid*x*x-trace*x*(x*x+1)
        assert x*x*z*(z-2+trace) == (1-x)**2*(x*x+1-trace*x)
    expansion = (0, 1, -Q(1, 12), Q(1, 360))
    terms = [0]*7
    for i, j in product(range(4), repeat=2):
        terms[i+j] += expansion[i]*(expansion[j]-int(j == 1))
    assert terms[:4] == [0, 0, 0, -Q(1, 12)]
    # x = a + b sqrt(13) at each proposed root of the Fourier comparison.
    for a, b in ((Q(1, 4), 0), (Q(17, 4), -1)):
        u, v = 2*a-Q(1, 2), 2*b+1
        assert (u*u+13*v*v, 2*u*v) == (9+16*a, 16*b)
    assert Q(7, 2)**2 < 13 < 4**2


def read(name, fields, count):
    with (ROOT/name).open("r", encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == count and all(len(row) == len(fields.split()) for row in rows)
    for row in rows:
        for lo, hi in zip(row[2::2], row[3::2], strict=True):
            assert lo <= hi <= lo+1
    return rows


def pi_interval(bits):
    n = bits//2+16
    assert n % 2 == 0

    def term(i):
        power = 2*i+1
        return 4*(Q(1, power*2**power)+Q(1, power*3**power))

    s = sum(term(i)-term(i+1) for i in range(0, n, 2))
    unit = 2**bits
    lo, hi = Q(floor(unit*s), unit), Q(ceil(unit*(s+term(n))), unit)
    assert 3 < lo < hi < Q(22, 7) and hi-lo < Q(1, 2**128)
    return lo, hi


def sqrt13(bits):
    unit = 2**bits
    left, right = 3*unit, 4*unit
    while left+1 < right:
        mid = (left+right)//2
        if mid**2 > 13*unit**2:
            right = mid
        else:
            left = mid
    assert left**2 < 13*unit**2 < right**2
    return Q(left, unit), Q(right, unit)


def cos_interval(x, bits):
    total = term = Q(1)
    for n in range(1, 129):
        term = -term*x*x/(2*n*(2*n-1))
        if n >= 2 and abs(term)*2**bits < 1:
            return min(total, total+term), max(total, total+term)
        total += term
    raise ArithmeticError("cosine")


def encloses(row, pairs):
    for lo, hi, (left, right) in zip(row[2::2], row[3::2], pairs, strict=True):
        if not 0 <= right-left <= Q(1, 2**128):
            return False
        if not lo <= left*GRID <= right*GRID < lo+1:
            return False
        if not hi-1 < left*GRID <= right*GRID <= hi:
            return False
    return True


def compare(critical, patterns, bits):
    pi = pi_interval(bits)
    s = sqrt13(bits)

    def level(left, right):
        assert 0 < left <= right < pi[0]
        return 2-2*cos_interval(left, bits)[1], 2-2*cos_interval(right, bits)[0]

    start = level(pi[0]*(s[0]-3), pi[1]*(s[1]-3))
    assert 0 < start[1]-start[0] < Q(1, 2**128)

    @lru_cache(None)
    def z(u):
        exact = {Q(1, 2): 4, Q(1, 3): 3, Q(1, 4): 2, Q(1, 6): 1}
        if u in exact:
            return exact[u], exact[u]
        return level(2*u*pi[0], 2*u*pi[1])

    def diff(a, b):
        return a[0]-b[1], a[1]-b[0]

    for m, row in zip(range(4, 129, 2), critical, strict=True):
        k = row[1]
        assert row[0] == m and 1 <= k < m//2
        assert (2*k+3*m)**2 < 13*m*m < (2*k+2+3*m)**2
        left, right = diff(start, z(Q(k, m))), diff(z(Q(k+1, m)), start)
        if min(left[0], right[0]) <= 0 or not encloses(row, (z(Q(1, m)), left, right)):
            return None
    for (k, m), row in zip(product(range(1, 9), (64, 128, 256, 512, 1024)),
                            patterns, strict=True):
        assert (k, m) == row[:2]
        r = tuple((2*k*p/m)**2 for p in pi)
        assert 0 < r[0] <= r[1] < start[0]
        current = z(Q(k, m))
        left, right = diff(r, current), diff(z(Q(k+1, m)), r)
        ratios = [12*x*a/b**3 for x, a, b in product(current, left, r)]
        if not encloses(row, (r, left, right, (min(ratios), max(ratios)))):
            return None
    return start


def verify(start, critical, patterns, details):
    failures = []
    if not Q(265, 100) < start[0] <= start[1] < Q(266, 100):
        failures.append("R0")
    assert critical[0][1] == critical[1][1] == 1
    for a, b in zip(critical, critical[1:]):
        assert b[1] in (a[1], a[1]+1)
    bounds = []
    for m, k, z1, _, a, b, c, d in critical:
        assert z1 > 0 and a > 0 and c > 0
        bounds.append((m, min(a, c), min(b, d)))
        if details:
            print("cells", m, "faster pairs near uniform", k, "first threshold from", Q(z1, GRID))
    candidates = [m for m, _, h in bounds if all(n == m or h < l for n, l, _ in bounds)]
    if candidates != [76]:
        failures.append(("closest threshold", candidates))
    for i, row in enumerate(patterns):
        k, m, lo, hi, a, _, b, _, c, d = row
        assert 0 < lo <= hi and Q(hi, GRID) < start[0]
        if min(a, b) <= 0:
            failures.append(("count at prescribed level", k, m))
        if not Q(9, 10) < Q(c, GRID) <= Q(d, GRID) < 1:
            failures.append(("ratio", k, m))
        if m > 64:
            assert patterns[i-1][:2] == (k, m//2)
            if patterns[i-1][-1] >= c:
                failures.append(("doubling", k, m))
        if details:
            print("index", k, "cells", m, "normalized angle factor", Q(c, GRID), Q(d, GRID))
    return failures


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    identities()
    critical = read("critical.csv", "m pairs z1_lo12 z1_hi12 left_lo12 left_hi12 "
                    "right_lo12 right_hi12", 63)
    patterns = read("patterns.csv", "k m r_lo12 r_hi12 left_lo12 left_hi12 "
                    "right_lo12 right_hi12 u_lo12 u_hi12", 40)
    for bits in (192, 256, 384, 512):
        start = compare(critical, patterns, bits)
        if start is not None:
            break
    if start is None:
        raise ArithmeticError("Unresolved comparison or wrong table contents")
    failures = verify(start, critical, patterns, args.details)
    print("382 checked the transfer identities, 63 threshold rows and 40 tuned cases.")
    print("misses", failures)


if __name__ == "__main__":
    main()
