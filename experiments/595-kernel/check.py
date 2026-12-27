"""Exact replay by linear coefficient propagation and a local matrix recurrence."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def data(file, header, count):
    with (ROOT/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == count
    return rows


def rebuild(n, mode):
    order = sorted(((i, j) for i, j in product(range(n), repeat=2) if i >= j),
                   key=lambda k: (k[0]-k[1], k[1]))
    r = {(i, j): [int(t == i)+int(t == j) for t in range(n)] for i, j in order}
    rows = []
    for i, j in order:
        v = r[i, j]
        rows.append([v[x]*v[y]*(1 if x == y else 2) for x, y in order])
        w = [0, 1, (3*i+2*j) % 5-2][mode]
        # Scatter into intervals with both endpoints strictly outside.
        for a in range(i+1, n):
            for b in range(j):
                for k in range(j, i+1):
                    r[a, b][k] += w*v[k]
    return rows


def stats(n, rows):
    size = n*(n+1)//2
    assert len(rows) == size
    # Rank-one products from a uniform launch. No amplitude choice
    # changes the direction of this output.
    uniforms = [[sum(row)*x*x for x in (1, 2, 4)] for row in rows]
    assert all(b == 4*a and c == 16*a for a, b, c in uniforms) and uniforms[0][0]
    matrix = [list(map(Q, row+[int(i == j) for j in range(size)]))
              for i, row in enumerate(rows)]
    assert [row[i] for i, row in enumerate(rows)] == [4]*n+[2]*(size-n)
    assert all(not any(row[i+1:]) for i, row in enumerate(rows))
    determinant = 1
    for i, row in enumerate(matrix):
        pivot = row[i]
        determinant *= pivot
        matrix[i] = [x/pivot for x in row]
        for j, other in enumerate(matrix):
            if i != j and other[i]:
                matrix[j] = [x-other[i]*y for x, y in zip(other, matrix[i], strict=True)]
    assert determinant == 2**(n+size)
    rank = sum(bool(row[i]) for i, row in enumerate(matrix))
    norm = max(abs(x) for row in rows for x in row)
    inverse = max(8*abs(x) for row in matrix for x in row[size:])
    return size, rank, determinant, norm, inverse, 1


def vector(i):
    return [(5, 0), (3, 4), (-4, 3), (0, -5)][i % 4]


def front(axis):
    result = {}
    k = {}
    for i, j in product(range(9), repeat=2):
        if i*j == 0:
            block = [[Q(1), Q(0)], [Q(0), Q(1)]]
        else:
            a, b, c = k[i-1, j], k[i, j-1], k[i-1, j-1]
            v = vector((i-1, j-1)[axis])
            block = [[a[s][t]+b[s][t]-c[s][t]
                      -v[s]*(v[0]*c[0][t]+v[1]*c[1][t])/100
                      for t in range(2)] for s in range(2)]
        k[i, j] = block
        p, q = vector((i, j)[axis])
        raw = 5*(p*block[0][0]+q*block[1][0])
        assert (i*j != 0) or raw == 5*p
        result[i, j] = 5*p, raw*100**min(i, j)
    return result


def verify(details):
    tests = data("tests.csv", "n mode size rank determinant largest inverse uniform", 36)
    controls = data("controls.csv", "i j dotA dotB scaledA scaledB", 81)
    for row, (n, mode) in zip(tests, product(range(2, 14), range(3)), strict=True):
        assert row == (n, mode, *stats(n, rebuild(n, mode)))
    a, b = front(0), front(1)
    changed = [0, 0]
    for row, (i, j) in zip(controls, product(range(9), repeat=2), strict=True):
        assert row == (i, j, a[i, j][0], b[i, j][0], a[i, j][1], b[i, j][1])
        assert row[2] == b[j, i][0] and row[4] == b[j, i][1]
        for col in (0, 1):
            if row[2+col]*100**min(i, j) != row[4+col]:
                changed[col] += 1
    assert min(changed) > 0
    if details:
        print("Largest absolute entries of 8 times inverse", max(t[-2] for t in tests))
        print("Interior readings changed by matrix propagation", changed)
    print("595 verified 36 product matrices and 81 paired kernel readings")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
