"""Independent determinant and derivative checks for the continuous movie."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(file, labels):
    with (ROOT/file).open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == labels.split()
        return [tuple(map(int, row)) for row in data]


def spectrum(tests):
    def k2(count):
        terms = sum(F((-1)**j, (2*j+1)*q**(2*j+1))
                    for j in range(count) for q in (2, 3))
        return (terms/12)**2

    small, large = k2(40), k2(41)
    assert 0 < small < large
    labels = [(h, j) for h in (1, 2, 4, 8, 16, 32) for j in range(1, 2*h+2)]
    for label, row in zip(labels, tests, strict=True):
        h, n, kind, left, right = row
        assert label == (h, n)
        d = 4*h*h-n*n
        if d <= 0:
            assert (kind, left, right) == (0, 0, 0)
            continue
        if small*d > 16:
            assert (kind, left, right) == (-1, 0, 0)
            continue
        assert large*d < 16
        assert kind == 1 and 0 < left < right == left+1 < 5*10**11
        for stamp in (left, right):
            s = F(stamp, 10**12)
            # The determinant is bilinear in the two diagonal entries.
            dets = [(n*n*x+2-4*s)*(32*s-d*y)-16*s*(1-2*s)
                    for x, y in product((small, large), repeat=2)]
            if stamp == left:
                assert max(dets) < 0
            else:
                assert min(dets) > 0


def derivatives(c, y, z):
    c, y = F(c), F(y)
    i = y*y
    q = (1-2*c*c-16*i)/c
    d = 4*c+q
    assert d
    # Generic. Let X'=Y'=X'''=Y'''=Y''=0 at the point.
    diff = q*c/4
    x2 = diff+F(1, 4)-1/(4*y**4)
    alpha = 4*c/(q*d)
    beta = z*alpha

    def full(a1, b1, x4, y4):
        # Differentiate C²=1/2−8I−2ab(H−K) and compute receiver equation.
        cx, cy = -a1*diff/c, -b1*diff/c
        diff_xy = x4-x2*x2+x2+y4/y
        square_xy = -16*i*x2-2*(a1*b1*diff+diff_xy)
        mixed = (square_xy-2*cx*cy)/(2*c)
        return 4*mixed-(1-c*c-2*i)*c

    # Reduced. Choose X'=1/(2y²), Y'=0 so both I derivatives are 1.
    def reduced(q1, u, v):
        cx, cy = -(16+c*q1)/d, -16/d
        ixy = 2*i*(u+1/(4*i*i))-2*y*v
        mixed = -(16*ixy+(4*cx+q1)*cy)/d
        h = u-F(1, 4)
        k = v/y-1/(4*y**4)
        return q*mixed-(h-k)*(1-c*c-2*i)

    def changes(fn, values):
        # The equations are affine in each tested highest derivative.
        base = fn(*values)
        out = []
        for j in range(len(values)):
            args = list(values)
            args[j] += 1
            out.append(fn(*args)-base)
        return out
    return changes(full, (alpha, beta, 0, 0)), changes(reduced, (0, 0, 0))


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(x*(-1)**j*det([row[:j]+row[j+1:] for row in rows[1:]])
               for j, x in enumerate(rows[0]))


def controls():
    assert abs(det([[1, 0, 0, 0], [0, 0, 0, 1],
                    [1, 1, 1, 1], [1, -1, 1, -1]])) == 2
    assert abs(det([[1, 0, 0], [1, 1, 1], [1, -1, 1]])) == 2
    for c, y, z in product((2, 3, 4), range(1, 7), range(-1, 2)):
        full, reduced = derivatives(c, y, z)
        assert full == [-z, -1, F(-4, c), F(-4, c*y)]
        assert reduced[1] == -y*reduced[2] and reduced[0]
        # These unweighted direction columns are linearly independent.
        yield c, y, z, sum(bool(x) for x in full), sum(bool(x) for x in reduced)


def verify(details):
    trials = read("tests.csv", "h n kind left12 right12")
    checks = read("controls.csv", "C y z rank4 rank3")
    spectrum(trials)
    assert checks == list(controls())
    if details:
        print("first bracket", trials[0])
        print("kinds", Counter(row[2] for row in trials))
        print("ranks", Counter(row[3:] for row in checks))
        print("exceptional controls", [row for row in checks
                                       if row[3:] != (3+int(bool(row[2])), 3)])
    print("619 verified", len(trials), len(checks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
