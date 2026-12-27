"""Certify phase profiles for all pairs of sites by Bernstein subdivision."""

import csv
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SCALE = 10**9
FIELDS = ("lo_pct", "hi_pct", "b1_milli", "b2_milli", "b3_milli",
          "order", "index", "slope_lower_nano", "norm2_upper_nano", "passed")
PROFILES = ((0, 48, 80, -210, -60), (48, 86, 245, 0, -95), (86, 100, 245, 0, 0))
W = Q(2, 5)
SIN2 = [1, 0, -1]


def add(a, b):
    return [(a[j] if j < len(a) else 0)+(b[j] if j < len(b) else 0)
            for j in range(max(len(a), len(b)))]


def scale(x, a):
    return [x*v for v in a]


def product(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def square(a):
    return product(a, a)


def derivative(a):
    return [j*a[j] for j in range(1, len(a))] or [0]


def trim(a):
    a = list(a)
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def norms(d):
    # x derivatives of d(cos(theta)) are sin(theta)*p, r, sin(theta)*s.
    p = scale(-W, derivative(d))
    r = scale(W, add(product([0, 1], p), scale(-1, product(SIN2, derivative(p)))))
    s = scale(-W, derivative(r))
    d2, p2 = square(d), product(SIN2, square(p))
    a = add(scale(-4, product(d, r)), scale(-3, p2))
    # At order j the l-th power of lambda contributes
    # binom(k,l)/binom(j,l) to Bernstein coefficient k.
    for j in range(1, 5):
        for k in range(1, j+1):
            v = [Q(comb(k, l), comb(j, l)) if l <= k else 0 for l in range(5)]
            if j == 1:
                f = d2
            elif j == 2:
                f = add(scale(v[2]**2, square(d2)), scale(v[1]**2, p2))
            elif j == 3:
                imag = add(scale(v[1], r), scale(-v[3], product(d2, d)))
                f = add(scale(9*v[2]**2, product(d2, p2)), square(imag))
            else:
                real = add(scale(v[2], a), scale(v[4], square(d2)))
                imag = add(scale(v[1], s), scale(-6*v[3], product(d2, p)))
                f = add(square(real), product(SIN2, square(imag)))
            yield j, k, trim(f)


def bernstein(a, left, right):
    # Substitute z=left+(right-left)t by Horner's rule, then convert.
    power = [a[-1]]
    for coeff in reversed(a[:-1]):
        power = add([coeff], product(power, [left, right-left]))
    n = len(power)-1
    return [sum(Q(comb(i, j), comb(n, j))*power[j] for j in range(i+1))
            for i in range(n+1)]


def highest(b, depth):
    # De Casteljau at 1/2. For inputs on one integer grid, both
    # output vectors use a grid finer by 2^degree.
    if depth == 0:
        return max(b)
    n = len(b)-1
    left, right = [], []
    for i in range(n, -1, -1):
        left.append(b[0] << i)
        right.append(b[-1] << i)
        b = [x+y for x, y in zip(b, b[1:])]
    return max(highest(left, depth-1), highest(right[::-1], depth-1))


def upper(a):
    coeffs = bernstein(a, -1, 1)
    den = lcm(*(x.denominator for x in coeffs))
    ints = [int(den*x) for x in coeffs]
    return Q(highest(ints, 5), den << (5*(len(a)-1)))


def tests():
    for lo, hi, a, b, c in PROFILES:
        d = trim(scale(Q(1, 1000), [-b, a-3*c, 2*b, 4*c]))
        low = min(bernstein(d, Q(lo, 100), Q(hi, 100)))*SCALE//1
        for j, k, poly in norms(d):
            high = -((-upper(poly)*SCALE)//1)
            passed = int(low > 202000000 and high < 62500000)
            yield lo, hi, a, b, c, j, k, low, high, passed


def save(filename, rows):
    with (HERE/filename).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)
    print(filename, sum(r[-1] for r in rows), "of", len(rows), "passed",
          "min slope", min(r[-3] for r in rows), "max norm2", max(r[-2] for r in rows))


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    from check import control_rows
    save("tests.csv", list(tests()))
    save("controls.csv", list(control_rows()))
