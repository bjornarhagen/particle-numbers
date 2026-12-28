"""Independent updates of observation masses and fresh-action payoffs."""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LENGTHS = [*range(9), 12, 15, 16, 24, 31, 32, 48, 63, 64]
SIGNS = (-1, 0, 1)
VALUES = range(-3, 4)
POLICIES = ((-1, -1, 0, 1, 0, 1, 1), (-1, -1, -1, 0, 1, 1, 1))


def build(law):
    assert all(law.values()) and set(law) == set(range(-2, 3))
    assert [sum(u**k*p for u, p in law.items()) for k in range(3)] == [40, 0, 40]
    xs, ys, pairs = (defaultdict(Counter) for _ in range(3))
    for y, sign, (q, count) in product(range(423, 1124, 100), SIGNS, law.items()):
        x = y-100*sign+100*q
        xs[x][sign] += count
        ys[y][sign] += count
        pairs[x, y][sign] += count
    for groups, wanted in ((xs, 400), (ys, 320)):
        assert sum(max(g.values()) for g in groups.values()) == wanted
    blocks = []
    for y in ys:
        blocks.append(tuple(tuple(pairs[y-100*d, y][s] for s in SIGNS) for d in VALUES))
    assert len(pairs) == 56 and len(set(blocks)) == 1
    return blocks[0]


FRESH = (build({0: 6, 1: 16, -1: 16, 2: 1, -2: 1}),
         build({0: 24, 1: 4, -1: 4, 2: 4, -2: 4}))
MASSES = tuple(tuple(map(sum, table)) for table in FRESH)


def payoff(regime, policy):
    return sum(row[vote+1] for row, vote in zip(FRESH[regime], POLICIES[policy]))


def optimal(a, b):
    # The unrestricted reader sees the full pair after the past history.
    return sum(max(a*x+b*y for x, y in zip(left, right))
               for left, right in zip(*FRESH))


def score(den, on_a, on_b):
    result = 0
    for regime, count in enumerate((on_a, on_b)):
        result += count*payoff(regime, 0)+(den-count)*payoff(regime, 1)
    return result


def advance(states, invert=False, backwards=False):
    # Signed counts for |d|=0,1,2. The fourth follows from the length.
    # Invert switches the generating regime. Backwards also reverses
    # the evidence credited to that observation.
    aa, bb = MASSES[::-1] if invert else MASSES
    weights = [(aa[3], bb[3])]+[(aa[i]+aa[-1-i], bb[i]+bb[-1-i]) for i in (2, 1, 0)]
    step = -1 if backwards else 1
    out = {}
    for (x, y, z), (a, b) in states.items():
        keys = ((x+step, y, z), (x, y+step, z), (x, y, z+step), (x, y, z))
        for key, (u, v) in zip(keys, weights):
            m, k = out.get(key, (0, 0))
            out[key] = (m+a*u, k+b*v)
    return out


def sums(n, law):
    # Sum the independent signed changes and the noise separately.
    values = Counter({0: 1})
    for draw in ({i: 1 for i in SIGNS}, law):
        for _ in range(n):
            next_values = Counter()
            for i, weight in values.items():
                for j, p in draw.items():
                    next_values[i+j] += weight*p
            values = next_values
    return values


def select(states, condition):
    a = b = 0
    for key, (u, v) in states.items():
        if condition(key, u, v):
            a += u
            b += v
    return a, b


def verify_fresh():
    assert Fraction(FRESH[0][4][1], MASSES[0][4]) == Fraction(16, 23)
    assert Fraction(FRESH[1][4][2], MASSES[1][4]) == Fraction(24, 32)
    assert optimal(1, 1) == score(1, 0, 0) == 140
    assert optimal(1, 0)+optimal(0, 1) == score(1, 1, 0) == 170
    assert all(v > 0 for law in MASSES for v in law)


def verify_tests(data):
    states = {(0, 0, 0): (1, 1)}
    for n in range(max(LENGTHS)+1):
        if n:
            states = advance(states)
        if n not in LENGTHS:
            continue
        den = 120**n
        assert tuple(map(sum, zip(*states.values()))) == (den, den)
        choices = [(0, 0), (den, den), (den, 0)]
        choices.append(select(states, lambda k, u, v: u > 2*v))
        choices.append(select(states, lambda k, u, v: u > v))
        for threshold in (1, 0):
            choices.append(select(states, lambda k, u, v: 2*(k[0]+k[2])-n > threshold))
        sum_a = sums(n, {-2: 1, -1: 16, 0: 6, 1: 16, 2: 1})
        sum_b = sums(n, {-2: 4, -1: 4, 0: 24, 1: 4, 2: 4})
        keep = [k for k in sum_a if sum_a[k] > 2*sum_b[k]]
        choices.append((sum(sum_a[k] for k in keep), sum(sum_b[k] for k in keep)))
        for repeat in (1, n):
            pair = [0, 0]
            if n:
                for i, (u, v) in enumerate(zip(*MASSES)):
                    if Fraction(u, v)**repeat > 2:
                        for r in range(2):
                            pair[r] += MASSES[r][i]*(den//120)
            choices.append(tuple(pair))
        for rule, pair in enumerate(choices):
            assert data[n, rule] == (den, *pair, score(den, *pair))
        assert data[n, 3][-1] == sum(optimal(*w) for w in states.values())


def verify_controls(data):
    fresh = normal = stale = reversed_old = {(0, 0, 0): (1, 1)}
    for _ in range(8):
        normal = advance(normal)
        stale = advance(stale, invert=True)
        reversed_old = advance(reversed_old, invert=True, backwards=True)
    for t in range(17):
        if t:
            fresh, normal, stale, reversed_old = map(advance, (fresh, normal, stale, reversed_old))
        den = 2*120**(t+8)
        for mode, length, states, factor in [
                (0, t+8, normal, 2),
                (1, t+8, stale, 2),
                (3, t, fresh, 2*120**8),
                (4, t-8, reversed_old, 2)]:
            for rule in (3, 5):
                if rule == 3:
                    reference = normal if mode == 1 else states
                    pair = select(states, lambda k, u, v: reference[k][0] > 2*reference[k][1])
                else:
                    pair = select(states, lambda k, u, v: 2*(k[0]+k[2])-length >= 2)
                a, b = (x*factor for x in pair)
                assert data[t, mode, rule] == (den, a, b, score(den, a, b))
                if mode in (0, 3, 4) and rule == 3:
                    bound = factor*sum(optimal(*w) for w in states.values())
                    assert data[t, mode, rule][-1] == bound
        for rule in (3, 5):
            for i, v in enumerate(data[t, 2, rule]):
                assert 2*v == data[t, 0, rule][i]+data[t, 1, rule][i]


def load(name, header, keys):
    result = {}
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for key, row in zip(keys, reader, strict=True):
            assert len(row) == len(header.split())
            assert tuple(map(int, row[:len(key)])) == key
            den, a, b, hits = map(int, row[len(key):])
            assert den > 0 and 0 <= a <= den and 0 <= b <= den and 0 <= hits <= 240*den
            result[key] = den, a, b, hits
    return result


def accuracy(row):
    return Fraction(row[-1], 240*row[0])


def report(tests, controls):
    for n in LENGTHS:
        print("n", n, [round(float(accuracy(tests[n, i])), 7) for i in range(10)])
    for rule in (3, 5):
        regret = 0
        for t in range(17):
            scores = [accuracy(controls[t, i, rule]) for i in range(5)]
            regret += scores[3]-scores[1]
            print("rule", rule, "t", t, [round(float(v), 7) for v in scores])
        print("extra expected errors vs reset", float(regret))


def verify(details):
    verify_fresh()
    tests = load("tests.csv", "n rule den onA onB correct", product(LENGTHS, range(10)))
    verify_tests(tests)
    controls = load("controls.csv", "t mode rule den onA onB correct",
                    product(range(17), range(5), (3, 5)))
    verify_controls(controls)
    if details:
        report(tests, controls)
    print("650 verified 180 history comparisons and 170 switching controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
