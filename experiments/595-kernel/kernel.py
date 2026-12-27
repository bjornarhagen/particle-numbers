"""Finite tests of product synthesis and a first arrival with a matrix force."""

import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def wave(sites, mode, f):
    # Evaluate squared responses directly for one positive shape.
    signal = {}
    for i, j in sites:
        r = f[i]+f[j]
        for a in range(j+1, i):
            for b in range(j+1, a+1):
                weight = (0, 1, (3*a+2*b) % 5-2)[mode]
                r += weight*signal[a, b]
        signal[i, j] = r
    return [a*a for a in signal.values()]


def product_test(n, mode):
    sites = [(i, i-d) for d in range(n) for i in range(d, n)]
    size = len(sites)

    def read(*boost):
        return wave(sites, mode, [1+boost.count(i) for i in range(n)])

    base = read()
    one = [read(i) for i in range(n)]
    rows = [[] for _ in sites]
    for i, j in sites:
        both = read(i, j)
        for k in range(size):
            x = both[k]+base[k]-one[i][k]-one[j][k]
            if i == j:
                assert x % 2 == 0
                x //= 2
            rows[k].append(x)

    # Eliminate in order of increasing interval length, storing 8 times
    # the inverse. Verify divisibility instead of rounding the entries.
    determinant = 1
    inv = []
    for i, row in enumerate(rows):
        assert not any(row[i+1:])
        determinant *= row[i]
        y = [0]*size
        y[i] = 8
        for j in range(i):
            if row[j]:
                y = [u-row[j]*v for u, v in zip(y, inv[j], strict=True)]
        assert row[i] and all(u % row[i] == 0 for u in y)
        inv.append([u//row[i] for u in y])
    uniform = int(any(base))
    assert wave(sites, mode, [3]*n) == [9*x for x in base]

    def largest(data):
        return max(abs(x) for row in data for x in row)
    return n, mode, size, size, determinant, largest(rows), largest(inv), uniform


def response(pick):
    # Only K applied to the source vector is needed.
    vectors = [(5, 0), (3, 4), (-4, 3), (0, -5)]
    cells = {}
    result = {}
    for i in range(9):
        for j in range(9):
            x, y = Q(5), Q(0)
            for a in range(i):
                for b in range(j):
                    p, q = cells[a, b]
                    x -= p
                    y -= q
            u, v = vectors[(i, j)[pick] % 4]
            reading = u*x+v*y
            cells[i, j] = (u*reading/100, v*reading/100)
            scaled = reading*100**min(i, j)
            assert scaled.denominator == 1
            result[i, j] = 5*u, int(scaled)
    return result


def controls():
    a, b = response(0), response(1)
    for i, j in a:
        yield i, j, a[i, j][0], b[i, j][0], a[i, j][1], b[i, j][1]


def save(name, columns, rows):
    data = list(rows)
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    tests = (product_test(n, w) for n in range(2, 14) for w in range(3))
    save("tests.csv", "n mode size rank determinant largest inverse uniform", tests)
    save("controls.csv", "i j dotA dotB scaledA scaledB", controls())
