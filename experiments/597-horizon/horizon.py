"""Two quartic measurement maps on the finite interval arrays of study 595."""

import csv
from itertools import combinations_with_replacement, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def probes(n, mode, degree):
    for boost in combinations_with_replacement(range(n), degree):
        f = [1+boost.count(i) for i in range(n)]
        response = {}
        for length in range(n):
            for i in range(length, n):
                j = i-length
                value = f[i]+f[j]
                if mode:
                    for a in range(j+1, i):
                        for b in range(j+1, a+1):
                            value += ((3*a+2*b) % 5-2)*response[a, b]
                response[i, j] = value
        yield [x*x for x in response.values()]


def coefficients(y):
    # Coordinates of y^T D y as a linear functional on symmetric D.
    return [a*y[j]*(1 if i == j else 2)
            for i, a in enumerate(y) for j in range(i+1)]


def paired(profiles):
    for f, g in combinations_with_replacement(profiles, 2):
        both = coefficients([x+y for x, y in zip(f, g, strict=True)])
        yield [x-y-z for x, y, z in zip(both, coefficients(f), coefficients(g), strict=True)]


def rank(rows):
    basis = {}
    for row in rows:
        for j, v in enumerate(row):
            factor = v % 101
            if not factor:
                continue
            if j not in basis:
                scale = pow(factor, -1, 101)
                basis[j] = [x*scale % 101 for x in row]
                break
            pivot = basis[j]
            for k in range(j, len(row)):
                row[k] = (row[k]-factor*pivot[k]) % 101
    return len(basis)


def tests():
    for n, mode in product(range(2, 7), range(2)):
        m = n*(n+1)//2
        real = rank(map(coefficients, probes(n, mode, 4)))
        pair = rank(paired(probes(n, mode, 2)))
        yield n, mode, m, m*(m+1)//2, real, pair


def controls():
    def a(x, y):
        return x*x-y*y, 2*x*y

    def b(x, y):
        return x*x+y*y, 0

    def squared(*vectors):
        return sum(sum(coords)**2 for coords in zip(*vectors, strict=True))

    for x, y, z, w in product(range(1, 4), repeat=4):
        yield (x, y, z, w, squared(a(x, y)), squared(b(x, y)),
               squared(a(x, y), a(z, w)), squared(b(x, y), b(z, w)))


def write(file, header, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    write("tests.csv", "n mode sites unknowns real pair", tests())
    write("controls.csv", "f0 f1 g0 g1 a b sumA sumB", controls())
