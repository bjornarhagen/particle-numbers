"""Independent verification by factoring the evaluation maps over F_101."""

import argparse
import csv
from itertools import product
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load(name, header):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        return [tuple(map(int, row)) for row in reader]


def compositions(n, d):
    if n == 1:
        yield (d,)
    else:
        for first in range(d+1):
            for rest in compositions(n-1, d-first):
                yield (first, *rest)


def check_evaluation(n, d):
    # Check the monomial basis directly at the prescribed positive nodes.
    powers = list(compositions(n, d))
    size = comb(n+d-1, d)
    assert len(powers) == size
    matrix = [[prod((k+1)**e for k, e in zip(node, exps, strict=True)) % 101
               for exps in powers] for node in powers]
    for j in range(size-1, -1, -1):
        pivot = next(k for k in range(j+1) if matrix[k][j])
        row = matrix.pop(pivot)
        for k in range(j):
            other = matrix[k]
            matrix[k] = [(a*row[j]-b*other[j]) % 101
                         for a, b in zip(other[:j], row[:j], strict=True)]
    return size


def check_array(n, mode):
    # Scatter linear coefficients to strictly enclosing intervals.
    order = sorted(((i, j) for i in range(n) for j in range(i+1)),
                   key=lambda site: site[0]-site[1])
    coeff = {p: [p.count(i) for i in range(n)] for p in order}
    for step, (i, j) in enumerate(order):
        v = coeff[i, j]
        squares = [(v[a]*v[b]*(2 if a != b else 1)) % 101 for a, b in order]
        assert not any(squares[step+1:])
        assert squares[step] == (2 if i != j else 4)
        weight = mode*((3*i+2*j) % 5-2)
        for a in range(i+1, n):
            for b in range(j):
                for t in range(n):
                    coeff[a, b][t] += weight*v[t]


def verify(details):
    tests = load("tests.csv", "n mode sites unknowns real pair")
    expected = []
    for n in range(2, 7):
        m = check_evaluation(n, 2)
        real = check_evaluation(n, 4)
        # Cross products of any basis span the symmetric matrices.
        # Products of all quadratics span the quartics.
        pair = comb(m+1, 2)
        assert pair > real
        for mode in range(2):
            check_array(n, mode)
            expected.append((n, mode, m, pair, real, pair))
    assert tests == expected

    controls = load("controls.csv", "f0 f1 g0 g1 a b sumA sumB")
    different = 0
    expected = []
    for a, b, c, d in product(range(1, 4), repeat=4):
        x, y = a*a+b*b, c*c+d*d
        gap = 4*(a*d-b*c)**2
        expected.append((a, b, c, d, x*x, x*x, (x+y)**2-gap, (x+y)**2))
        different += int(gap > 0)
    assert controls == expected
    if details:
        print("Largest ranks for real and paired queries", *tests[-1][-2:])
        print("Different sums", different, "of", len(controls))
    print("597 verified 10 rank comparisons and 81 norm identities")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
