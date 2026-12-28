"""Reconstruct all observations and compare exact matrix powers."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 10**80


def masses():
    laws = ({0: 6, 1: 16, -1: 16, 2: 1, -2: 1},
            {0: 24, 1: 4, -1: 4, 2: 4, -2: 4})
    return [[(laws[0].get(s-d, 0), laws[1].get(s-d, 0)) for s in (-1, 0, 1)]
            for d in range(-3, 4)]


CURRENT = masses()


def histories(code):
    groups = [[0, 0] for _ in range(2 if code else 4)]
    for d, row in enumerate(CURRENT, -3):
        idx = d % 2 if code else abs(d)
        for a, b in row:
            groups[idx][0] += a
            groups[idx][1] += b
    return sorted(groups, key=lambda pair: Fraction(*pair), reverse=True)


def exhaustive(symbols, flip, den):
    # Keep histories with identical unnormalized predictive masses together.
    states = {(1, 1): 1}
    for _ in range(8):
        next_states = Counter()
        for (x, y), multiplicity in states.items():
            for a, b in symbols:
                left = a*x*den+flip*(b*y-a*x)
                right = b*y*den+flip*(a*x-b*y)
                next_states[left, right] += multiplicity
        states = next_states
    total = (120*den)**8
    assert sum(x*m for (x, _), m in states.items()) == total
    assert sum(y*m for (_, y), m in states.items()) == total
    correct = 0
    for (x, y), times in states.items():
        for options in CURRENT:
            correct += times*max(x*a+y*b for a, b in options)
    return Fraction(correct, 240*total)-Fraction(7, 12)


def mul(x, y):
    a, b, c, d = x
    p, q, r, s = y
    return a*p+b*r, a*q+b*s, c*p+d*r, c*q+d*s


def power(matrix, n, initial=(1, 1)):
    out = (1, 0, 0, 1)
    while n:
        if n % 2:
            out = mul(out, matrix)
        matrix = mul(matrix, matrix)
        n //= 2
    a, b, c, d = out
    x, y = initial
    return a*x+b*y, c*x+d*y


def verify_row(code, hazard, row):
    n, r, run, nxt, upper, eight = row
    flip, den = hazard.numerator, hazard.denominator
    symbols = histories(code)
    best = exhaustive(symbols, flip, den)
    assert eight <= best*UNIT < eight+1
    length_one = hazard < Fraction(1, 27) and code == 0
    assert (n == 1) == length_one
    if hazard >= (Fraction(1, 6) if code else Fraction(3, 13)):
        assert row == (0,)*6 and best == 0
        return

    def update(pair):
        a, b = pair
        return a*(den-flip), b*flip, a*flip, b*(den-flip)

    strongest = update(symbols[0])

    def reaches(length, initial=(1, 1)):
        x, y = power(strongest, length, initial)
        return x > 2*y

    assert n > 0 and reaches(n) and not reaches(n-1)
    assert 0 <= r <= n and (best > 0) == (n <= 8)
    if flip:
        u, v = power(strongest, 128, (den-flip, flip))
        x, y = power(strongest, 1, (u, v))
        assert 2*y < x and x*v <= y*u
        initial = power(update(symbols[1]), 1, (u, v))
        assert reaches(r, initial) and (not r or not reaches(r-1, initial))
        p, _ = power(strongest, r)
        cap = Fraction(p*(u-2*v), 8*u*(120*den)**r)
    else:
        assert r == 0
        cap = Fraction(1, 8)
    assert best <= cap and upper-1 < cap*UNIT <= upper
    for width, saved in ((n, run), (n+1, nxt)):
        x, y = power(strongest, width)
        actual = Fraction(x-2*y, 8*(120*den)**width)
        assert 0 < actual <= cap
        assert saved <= actual*UNIT < saved+1
        assert width > 8 or actual <= best


def grid(near):
    for code in (0, 1):
        if near:
            center = (Fraction(3, 13), Fraction(1, 6))[code]
            for places in (2, 4, 8, 12, 16):
                yield code, center-Fraction(1, 10**places)
        else:
            for pair in [(0, 1), (1, 50), (1, 27), (1, 10), (1, 6),
                         (1, 5), (23, 100), (3, 13), (1, 4), (1, 2)]:
                yield code, Fraction(*pair)


def verify(details):
    for name in ("tests.csv", "controls.csv"):
        with (ROOT/name).open(newline="") as stream:
            reader = csv.reader(stream)
            assert next(reader) == "code num den n r run next upper eight".split()
            for values, (code, h) in zip(reader, grid(name == "controls.csv"), strict=True):
                row = tuple(map(int, values))
                assert row[:3] == (code, h.numerator, h.denominator)
                verify_row(code, h, row[3:])
                if details:
                    print(code, h, *row[3:5], *(v/UNIT for v in row[5:]))
    print("658 verified 20 hazard comparisons and 10 near-cutoff bounds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
