"""Independent inverse-grid propagation with separate current actions."""

import argparse
import csv
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

HOME = Path(__file__).resolve().parent
Q = 8000
HAZARDS = (0, 2, 10, 50)
N = 2*Q+1
READ = [0, 3, 13, 1, 11]


def outcomes(law):
    weights = defaultdict(Counter)
    for s in (-1, 0, 1):
        for noise, count in law.items():
            weights[s-noise][s] += count
    even = sum(sum(row.values()) for d, row in weights.items() if d % 2 == 0)
    assert even in (48, 72)
    return weights, even//24


LAW_A, A = outcomes({-2: 1, -1: 16, 0: 6, 1: 16, 2: 1})
LAW_B, B = outcomes({-2: 4, -1: 4, 0: 24, 1: 4, 2: 4})


def preimages():
    bins = [[] for _ in range(N)]
    for i in range(N):
        for sign in (-1, 1):
            numerator = 19*(i-Q)+sign*Q
            j, rem = divmod(numerator, 20)
            j += int(rem > 10 or (rem == 10 and numerator > 0))
            bins[Q+j].append((i, A if sign > 0 else 5-A, B if sign > 0 else 5-B))
    return bins


BINS = preimages()


def advance(a, b, hazard):
    next_a, next_b = [0]*N, [0]*N
    for pos, parents in enumerate(BINS):
        p = q = 0
        for src, wa, wb in parents:
            p += wa*a[src]
            q += wb*b[src]
        exchange = hazard*(q-p)
        next_a[pos] = 100*p+exchange
        next_b[pos] = 100*q-exchange
    return next_a, next_b


def edges(error, budget, delayed):
    read = F(READ[budget], 1000)
    write = F(1, 50000) if budget else 0
    spread = (19*error+write)/20 if delayed else error
    positions = range(-Q, Q+1)
    result = {}
    for d in (-1, 0):
        # Solve the two interval tests for the integer grid index.
        shift = 1 if d == 0 else -1
        def prior(limit):
            updated = F(1, 8)+limit
            return Q*((20*updated-shift)/19 if delayed else updated)
        left = bisect_left(positions, prior(-spread-2*read))
        right = bisect_right(positions, prior(spread+2*read))
        result[d] = left, right
    return result


def response(d, offset):
    value = d+offset
    assert abs(value) != F(1, 2)
    return 0 if abs(value) < F(1, 2) else 1 if value > 0 else -1


def rewards(law, masses, ranges):
    low = high = minimum = maximum = 0
    den = sum(masses)
    for d, counts in law.items():
        x = response(d, -F(1, 16)-F(13, 1000))
        y = response(d, F(15, 16)+F(13, 1000))
        if x == y:
            assert d not in ranges
            minimum += counts[x]*den
            maximum += counts[y]*den
            continue
        assert y == x+1
        left, right = ranges[d]
        l = sum(masses[:left])
        h = sum(masses[right:])
        low += l
        high += h
        known = counts[x]*l+counts[y]*h
        minimum += known
        maximum += known+(counts[x]+counts[y])*(den-l-h)
    return low, high, minimum, maximum


def load(name):
    result = {}
    with (HOME/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == "H n budget den lowA highA lowB highB lower upper".split()
        for key, row in zip(product(HAZARDS, (128, 256), range(5)), rows, strict=True):
            assert len(row) == 10 and tuple(map(int, row[:3])) == key
            result[key] = tuple(map(int, row[3:]))
    return result


def verify(details):
    tables = load("controls.csv"), load("tests.csv")
    for hazard in HAZARDS:
        a, b = [0]*N, [0]*N
        a[Q] = b[Q] = 1
        radii = [F(1), F(1)]
        den = 1
        for n in range(1, 257):
            a, b = advance(a, b, hazard)
            den *= 500
            assert sum(a) == sum(b) == den and a == b[::-1]
            for k in range(2):
                radii[k] = (19*radii[k]+F(k, 50000))/20+F(1, 2*Q)
            if n % 128:
                continue
            for mode, table in enumerate(tables):
                limits = []
                for j in range(5):
                    cuts = edges(radii[int(j != 0)], j, mode)
                    u, v, x, y = rewards(LAW_A, a, cuts)
                    p, q, z, w = rewards(LAW_B, b, cuts)
                    assert table[hazard, n, j] == (den, u, v, p, q, x+z, y+w)
                    scale = 240*den
                    limits.append((10**6*(x+z)//scale, (10**6*(y+w)+scale-1)//scale))
                if details:
                    print("H n mode, bounds per million", hazard, n, mode, limits)
    print("661 verified 40 delayed and 40 immediate population bounds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
