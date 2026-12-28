"""Recover transition probabilities from fresh inputs and solve for bit occupancy."""

import argparse
import csv
from fractions import Fraction
from itertools import product
from math import floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**12
RATES = [(0, 1), (1, 50), (3, 100), (13, 426), (7, 200), (1, 27), (1, 10), (1, 2)]
COINS = [(0, 1), (1, 256), (1, 64), (1, 32), (1, 16), (1, 8), (1, 2), (1, 1)]


def counts():
    laws = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
    obs = [[[0, 0] for _ in range(3)] for _ in range(7)]
    parity = [[0, 0], [0, 0]]
    for law, masses in enumerate(laws):
        for s, q in product(range(-1, 2), range(-2, 3)):
            mass = masses[q+2]
            obs[s-q+3][s+1][law] += mass
            parity[law][(s-q) % 2] += mass
    return obs, parity


QUERIES, PARITY = counts()
LOW = (0, 0, 0, 1, 2, 2, 2)
HIGH = (0, 0, 1, 2, 1, 2, 2)
HITS = tuple(sum(row[s][j] for row, s in zip(QUERIES, policy, strict=True))
             for policy in (LOW, HIGH) for j in (0, 1))


def reduced(x):
    return x.numerator, x.denominator


def enter(x, y, z, w, unit):
    return [[even*x+odd*y, 120*unit-even*z-odd*w] for even, odd in PARITY]


def stationary(rate, transitions, unit):
    # Two linear equations from the conditional inflows to the true state.
    change, den = rate
    stay = den-change
    (a, c), (b, d) = transitions
    l = 120*unit*den-stay*(c-a)
    m = -change*(d-b)
    n = -change*(c-a)
    p = 120*unit*den-stay*(d-b)
    u, v = stay*a+change*b, change*a+stay*b
    det = l*p-m*n
    if det == 0:
        assert a == b == 0 and c == d == 120*unit
        return 0, 0, 1
    left, right = p*u-m*v, l*v-n*u
    assert 0 <= left <= det and 0 <= right <= det
    return left, right, det


def optimal_reward(a, b, den):
    score = 0
    for x, y in [(a, b), (den-a, den-b)]:
        for row in QUERIES:
            score += max(x*u+y*v for u, v in row)
    return Fraction(score, 240*den)


def simulate(rate, transitions, unit):
    # State order false-A, false-B, true-A, true-B. Each joint mass
    # starts with common denominator two and grows by an integer factor.
    change, den = rate
    kernel = []
    for bit, old in product((0, 1), repeat=2):
        on = transitions[old][bit]
        kernel.append([f*(change if old != current else den-change)
                       for f in (120*unit-on, on) for current in (0, 1)])
    step = 120*unit*den
    assert all(sum(row) == step for row in kernel)
    state = [1, 1, 0, 0]
    mass = 2
    total = 0
    for n in range(1, 513):
        total = total*step+sum(x*h for x, h in zip(state, HITS, strict=True))
        if n in (1, 128, 512):
            assert sum(state) == mass
            if n == 1:
                assert total*12 == 7*120*mass
            else:
                yield total*SCALE//(120*mass*n)
        state = [sum(p*w for p, w in zip(column, state, strict=True))
                 for column in zip(*kernel, strict=True)]
        mass *= step


def optima(rate):
    # Reconstruct both quadratics from transition weights at 0, 1/2, 1.
    obs = [stationary(rate, enter(i, 0, 0, 2, 2), 2) for i in range(3)]
    x, y, z = (a-2*b for a, b, _ in obs)
    c, t, u = (m for _, _, m in obs)
    assert x == 0
    a, b = 4*y-z, 2*z-4*y
    e, f = 4*t-u-3*c, 2*u+2*c-4*t
    base = Fraction(7, 12)
    assert b <= 0 and c > 0 and e > 0 and f >= 0
    if a <= 0:
        return 0, 0, floor(base*SCALE)
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(120):
        p = (lo+hi)/2
        slope = a*c+2*b*c*p+(b*e-a*f)*p*p
        if slope > 0:
            lo = p
        else:
            hi = p
    lower = base+(a*lo+b*hi*hi)/(8*(c+e*hi+f*hi*hi))
    upper = base+(a*hi+b*lo*lo)/(8*(c+e*lo+f*lo*lo))
    assert lower*SCALE//1 == upper*SCALE//1
    assert floor(lo*SCALE) == floor(hi*SCALE)
    return (-a*SCALE)//b, floor(lo*SCALE), floor(lower*SCALE)


def challenge(rate):
    best = Fraction(0)
    total = wins = 0
    for key in product((0, 1, 2, 4, 8, 32, 64), repeat=4):
        reward = optimal_reward(*stationary(rate, enter(*key, 64), 64))
        total += 1
        wins += 12*reward > 7
        if reward > best:
            best, witness = reward, key
    return total, wins, *witness, *reduced(best)


def verify(details):
    with (ROOT/"tests.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "rn rd pn pd an ad bn bd num den first128 first512".split()
        for (rate, (x, size)), row in zip(product(RATES, COINS), table, strict=True):
            transitions = enter(x, 0, 0, size, size)
            a, b, den = stationary(rate, transitions, size)
            hits = sum(t*v for t, v in zip(HITS, (den-a, den-b, a, b), strict=True))
            accuracy = Fraction(hits, 240*den)
            expected = (*rate, x, size, *reduced(Fraction(a, den)), *reduced(Fraction(b, den)),
                        *reduced(accuracy), *simulate(rate, transitions, size))
            assert tuple(map(int, row)) == expected, (rate, x, size)
            if details and size == 32:
                print(rate, "accuracy odds", accuracy, Fraction(a, b))
    with (ROOT/"controls.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "rn rd cutoff optimum accuracy total above x y z w num den".split()
        for rate, row in zip(RATES, table, strict=True):
            expected = (*rate, *optima(rate), *challenge(rate))
            assert tuple(map(int, row)) == expected, (rate, expected)
    print("663 verified 64 bit experiments and 8 optima with 19208 transition comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
