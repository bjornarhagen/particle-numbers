"""Closed forms for the three joint scans, locality bound and selection control."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from math import cos, floor, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**12


def load(name, sibling=None):
    p = HERE/name
    if not p.exists() and sibling:
        p = HERE.parent/sibling
    with p.open(newline="") as handle:
        src = csv.reader(handle)
        return next(src), [tuple(map(int, row)) for row in src]


def match(row, leading, values):
    assert row[:len(leading)] == tuple(leading)
    assert len(row) == len(leading)+len(values)
    diffs = [abs(saved-floor(UNIT*x+.5)) for saved, x in zip(row[len(leading):], values)]
    assert max(diffs) <= 1, (row, values)
    return max(diffs)


def scan(model, k, j):
    v, r = cos(k*pi/16), sin(k*pi/16)
    x, y = cos(j*pi/8), -sin(j*pi/8)
    path = v*x
    rows = []
    for detector, pair in [(0, 0), (0, r*y if model != 1 else 0),
                           (v, x) if model != 2 else (0, 0)]:
        probs = [(1+a*path+b*detector+a*b*pair)/4 for a in (1, -1) for b in (1, -1)]
        assert min(probs) >= -1e-12
        assert abs(sum(probs)-1) < 1e-12
        assert abs(probs[0]+probs[1]-(1+path)/2) < 1e-12
        assert abs(probs[0]+probs[2]-(1+detector)/2) < 1e-12
        rows.extend(probs)
    return rows


def check_scan():
    fields, rows = load("tests.csv")
    assert fields == ["case", "k", "j"]+[x+y for x in "xyz" for y in ("00", "01", "10", "11")]
    old_fields, old = load("544-tests.csv", "544-eraser/tests.csv")
    assert old_fields[:8] == "case k j port purity joint d e".split()
    assert len(rows) == 432 and len(old) == 144
    delta = 0
    for idx, row in enumerate(rows):
        case, j0 = divmod(idx, 144)
        k, j = divmod(j0, 16)
        expected = scan(case, k, j)
        delta = max(delta, match(row, (case, k, j), expected))
        if case in (0, 1):
            orig = old[j0]
            assert orig[:3] == (0, k, j)
            assert abs(orig[3]/UNIT-sum(expected[:2])) < 1e-12
            assert all(abs(a-b) <= 1 for a, b in zip(orig[8:16], row[3:7]+row[11:15]))
        if case == 2:
            assert all(abs(a-b) <= 1 for a, b in zip(rows[j0][3:11], row[3:11]))
    return delta


def control(key, retention, e):
    score = sum(e[:3])-e[3]
    if key[0] in (1, 2, 3, 4, 5):
        assert abs(score) <= 2+1e-12
    return key, [retention, *e, score]


def quantum():
    for case in range(3):
        for k in range(9):
            z = sin(k*pi/16)**2
            h = sqrt(1+z)
            a = 0 if case == 2 else 1/h
            b = 0 if case == 1 else z/h
            assert (2*(a+b) > 2+1e-12) == (case == 0 and k > 0)
            yield control((case, k, -1, -1), 1, [a, a, b, -b])


def local():
    fields, rows = load("545-controls.csv", "545-detector/controls.csv")
    assert fields[5] == "delta" and fields[12:14] == ["cos", "sin"]
    totals = [0]*4
    for i, row in enumerate(rows[:80]):
        assert row[0] == 1 and row[2] == (0, 2, 6, 12)[i % 4]
        real, imag = row[12:14]
        x = -1 if real < 0 else 1
        z = -1 if row[5] < 550000 else 1
        # First detector sign follows the order, the second is constant.
        # For a tie the signal's second sign also becomes constant.
        correlations = [0, x*z, (imag > 0)-(imag < 0), z if imag == 0 else 0]
        totals = [a+b for a, b in zip(totals, correlations)]
        yield control((3, -1, row[1], row[2]), 1, correlations)
    yield control((4, -1, -1, -1), 1, [Fraction(n, 80) for n in totals])
    # At each setting half the pairs detect, and their product always
    # has the requested sign. Missing pairs contribute mean product zero.
    for case in (5, 6):
        m = Fraction(1, 2) if case == 5 else 1
        yield control((case, -1, -1, -1), 1 if case == 5 else .5, [m, m, m, -m])


def verify(detail):
    error = check_scan()
    fields, scores = load("controls.csv")
    assert fields == "case k g64 d keep e00 e01 e10 e11 s".split()
    theory = list(quantum())+list(local())
    assert len(theory) == len(scores) == 110
    for row, (indices, data) in zip(scores, theory):
        error = max(error, match(row, indices, data))
    if detail:
        print("largest last-place difference", error)
        print("classical S", Counter(row[-1]/UNIT for row in scores if row[0] == 3))
        print("pooled, all, accepted", [row[-1]/UNIT for row in scores[-3:]])
    print("547 verified 432 detector scans and 110 CHSH rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
