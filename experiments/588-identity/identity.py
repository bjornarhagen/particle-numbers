"""Exact midpoint precision budgets and discrete-ring derivatives."""

import csv
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def scales(k, p):
    r = Q(1, 1 << k)
    if p:
        left = r**(p+1)/(2*(p+1))
        return left, left, left*r/(p+2)
    value = Q(1, 1 << (1 << k))
    first = r*r*value/2
    return (first*(4*r+Q(2, 3)), first*(4*r+Q(7, 10)), first*r*r)


def budget(lower, upper):
    # The first precision with gap > twice the error is one above
    # the largest B with 2**B <= floor(2/gap).
    def bits(gap):
        return (2*gap.denominator//gap.numerator).bit_length()

    assert 0 < lower <= upper < 1
    return bits(upper)-1, bits(lower)


def precision():
    for d in (1, 3, 7, 15, 31):
        for k in (d.bit_length()+6, d.bit_length()+7):
            for p in (0, 2, 4, 8, 16, 32):
                lo, hi, area = scales(k, p)
                for dc in (1, 5, 10):
                    unit = Q(dc, 50)
                    v = budget(17*unit*lo**2, 23*unit*hi**2)
                    c = budget(12*unit*area**2, 32*unit*area**2)
                    yield d, k, p, dc, *v, *c


def readings(m, u):
    # Each row is a derivative on the entire periodic grid.
    width, top = 8*m+1, 4*m+4
    zero = [0]*width
    x, y = [zero, zero.copy()], [zero, zero.copy()]
    x[1][-m], x[1][m], y[1][m] = 5, u, isqrt(25-u*u)
    c = [[1]*width, zero]
    carrier, receiver = [], []
    for n in range(top+1):
        choose = [comb(n, j) for j in range(n+1)]

        def product(a, b, i):
            return sum(choose[j]*a[j][i]*b[n-j][i] for j in range(n+1))

        carrier.append([product(x, x, i)+product(y, y, i) for i in range(width)])
        receiver.append([product(c, c, i) for i in range(width)])
        if n >= top-1:
            continue

        def acceleration(a, i, linear, cr, vr):
            return (a[n][i-1]+a[n][(i+1) % width]+(linear-2)*a[n][i]
                    -cr*product(receiver, a, i)-vr*product(carrier, a, i))

        c.append([acceleration(c, i, 1, 1, 2) for i in range(width)])
        for v in (x, y):
            v.append([acceleration(v, i, 1, 2, 16) for i in range(width)])
    return [a[0] for a in carrier], [b[0] for b in receiver]


def ring():
    def first(a, b):
        return next((j, x-y) for j, (x, y) in enumerate(zip(a, b, strict=True))
                    if x != y)

    for m in range(1, 9):
        v0, c0 = readings(m, -5)
        for u in (-3, 0, 3, 5):
            v, c = readings(m, u)
            yield m, u, *first(v, v0), *first(c0, c)


def save(name, header, rows):
    data = list(rows)
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "d k p dc v_fail v_pass c_fail c_pass", precision())
    save("controls.csv", "m u v_order v_gap c_order c_gap", ring())
