"""Bound simple-mode onsets and check characteristic derivative matrices."""

import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**12


def wave_number():
    def atan(n, terms):
        return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(terms))

    lo = 16*atan(5, 20)-4*atan(239, 21)
    hi = 16*atan(5, 21)-4*atan(239, 20)
    return (lo/48)**2, (hi/48)**2


def classify(h, n, k_lo, k_hi):
    if n >= 2*h:
        return 0, 0, 0

    def sign(point):
        s = F(point, SCALE)
        t = 16*s*(1-2*s)
        d = n*n-4*h*h
        a = d*k_hi+32*s-t/(n*n*k_lo+2-4*s)
        b = d*k_lo+32*s-t/(n*n*k_hi+2-4*s)
        assert a <= b and (a > 0 or b < 0)
        return 1 if a > 0 else -1

    left, right = 0, SCALE//2
    assert sign(left) < 0
    if sign(right) < 0:
        return -1, 0, 0
    while right-left > 1:
        middle = (left+right)//2
        if sign(middle) < 0:
            left = middle
        else:
            right = middle
    return 1, left, right


def tests():
    k_lo, k_hi = wave_number()
    for h in (1, 2, 4, 8, 16, 32):
        for n in range(1, 2*h+2):
            yield h, n, *classify(h, n, k_lo, k_hi)


def rank(columns):
    basis = {}
    for r, s, factor in columns:
        degree = len(columns)-1
        col = [F(factor*r**(degree-j)*s**j) for j in range(degree+1)]
        for i in sorted(basis):
            col = [x-col[i]*y for x, y in zip(col, basis[i])]
        if any(col):
            pivot = next(i for i, v in enumerate(col) if v)
            basis[pivot] = [v/col[pivot] for v in col]
    return len(basis)


def controls():
    for c, y, z in product(range(2, 5), range(1, 7), (-1, 0, 1)):
        intensity = y*y
        q = F(1-2*c*c-16*intensity, c)
        d = 4*c+q
        ci = -16/d
        ciq = 16*q/d**3
        l = 2*q*ci*intensity-(1-c*c-2*intensity)
        full = rank([(1, 0, -z), (0, 1, -1), (1, 1, F(-4, c)), (1, -1, F(-4, c*y))])
        reduced = rank([(1, 0, q*ciq), (1, 1, l), (1, -1, -l/y)])
        yield c, y, z, full, reduced


def save(file, header, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "h n kind left12 right12", tests())
    save("controls.csv", "C y z rank4 rank3", controls())
