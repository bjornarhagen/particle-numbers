"""Finite sign codes and exact short-time blank-receiver bounds."""

import csv
from fractions import Fraction as Q
from itertools import accumulate
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def packing(m):
    size = 2**(m-1)
    code = []
    distance = m
    for x in range(size):
        nearest = m
        for y in code:
            direct = (x ^ y).bit_count()
            nearest = min(nearest, direct, m-direct)
            if 4*nearest < m:
                break
        else:
            code.append(x)
            distance = min(distance, nearest)
    products = set()
    primitive = 0
    for x in code:
        signs = []
        for i in reversed(range(m)):
            sign = 1-2*((x >> i) & 1)
            signs.extend([sign, -sign])
        primitive = max(primitive, max(map(abs, accumulate(signs))))
        products.add(tuple(signs[i-1]*s for i, s in enumerate(signs)))
    return m, size, len(code), distance, primitive, len(products)


def controls():
    for k in range(7):
        for n in (3072*2**k, 3072*2**k+2):
            for mode, q in enumerate((2*(n//3072), 2)):
                time = Q(48*q, n)
                # Difference of squared masses on the base of the cone.
                cell = Q(48, n*n)
                aligned = sum(cell for _ in range(q))
                alternating = sum((-1)**j*cell for j in range(q))
                leading = (aligned**2-alternating**2)/4
                radius = 66*time**4/n**2
                scaled = (leading-radius)*n**(2+2*mode)
                yield n, mode, q, time, leading, radius, scaled


def save(file, columns, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "m classes kept distance primitive adjacent",
         map(packing, range(2, 14)))
    save("controls.csv", "n mode q time leading radius scaled", controls())
