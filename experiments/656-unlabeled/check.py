"""Independent occupancy and query counts, with small exhaustive replay."""

import argparse
import csv
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HISTORY = ((1, 17, 23, 38, 23, 17, 1), (4, 8, 32, 32, 32, 8, 4),
           (12, 16, 24, 27, 24, 16, 1), (1, 16, 24, 27, 24, 16, 12))
NOISE = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4), (1, 15, 8, 4, 12), (12, 4, 8, 15, 1))
DEFAULT = (-1, -1, -1, 0, 1, 1, 1)
FAVOR_A = (-1, -1, 0, -1, 0, 1, 1)


def choose(p):
    padded = (0, 0, *p, 0, 0)
    out = []
    for idx, prefer in enumerate(DEFAULT):
        candidates = padded[6-idx:9-idx]
        best = max(candidates)
        out.append(prefer if candidates[prefer+1] == best else candidates.index(best)-1)
    return tuple(out)


@lru_cache(maxsize=None)
def reward(rule):
    scores = []
    for law in NOISE:
        correct = 0
        for q, s in product(range(-2, 3), range(-1, 2)):
            if rule[s-q+3] == s:
                correct += law[q+2]
        scores.append(correct)
    return tuple(scores)


def groups(n, bins):
    laws = [[sum(row[i] for i in cell) for cell in bins] for row in HISTORY]
    entries = tuple(range(len(bins)))
    powers = [[[mass**i for i in range(n+1)] for mass in row] for row in laws]

    def partition(left, prefix, weight):
        if len(prefix)+1 == len(bins):
            yield prefix+(left,), weight
        else:
            for i in range(left+1):
                yield from partition(left-i, prefix+(i,), weight*comb(left, i))

    for counts, coeff in partition(n, (), 1):
        yield counts, [coeff*prod(row[i][counts[i]] for i in entries) for row in powers]


def expected(n):
    # Two target laws per history law, stored as consecutive rows.
    scores = [[0]*5 for _ in range(8)]
    total = [[0]*4 for _ in range(3)]
    for (r, t, u, l, _), masses in groups(n, [[6], [5], [1], [0], [2, 3, 4]]):
        a, b, d, e = 3*r, 3*(t-r), 3*(u-l), 3*l
        estimate = a, b, n-a-b-d-e, d, e
        rule = choose(tuple(max(0, x) for x in estimate)) if n else DEFAULT
        good = reward(rule)
        for i, mass in enumerate(masses):
            total[0][i] += mass
            distance = sum(abs(n*NOISE[i][k]-40*estimate[k]) for k in range(5))
            for swap in (0, 1):
                row = scores[2*i+swap]
                row[2] += mass*good[i ^ swap]
                row[3] += mass if min(estimate) < 0 else 0
                row[4] += mass*distance
    for _, masses in groups(n, [[0, 6], [1, 5], [2, 4], [3]]):
        good = reward(FAVOR_A if masses[0] > 2*masses[1] else DEFAULT)
        for i, mass in enumerate(masses):
            total[1][i] += mass
            for swap in (0, 1):
                row = scores[2*i+swap]
                row[0] += mass*good[i ^ swap]
                if i < 2:
                    row[1] += mass*good[i ^ swap]
    for (minus, plus, _), masses in groups(n, [[0], [6], [1, 2, 3, 4, 5]]):
        c, d = 12**minus, 12**plus
        good = reward(choose(tuple(c*x+d*y for x, y in zip(NOISE[2], NOISE[3], strict=True))))
        for i, mass in enumerate(masses):
            total[2][i] += mass
            if i >= 2:
                for swap in (0, 1):
                    scores[2*i+swap][1] += mass*good[i ^ swap]
    assert all(t == [120**n]*4 for t in total)
    return scores


def brute(n):
    scores = [[0]*5 for _ in range(8)]
    for observed in product(range(-3, 4), repeat=n):
        mass = [prod(row[d+3] for d in observed) for row in HISTORY]
        fitted = [3*observed.count(3), 3*(observed.count(2)-observed.count(3)),
                  n-3*(observed.count(-2)+observed.count(2)),
                  3*(observed.count(-2)-observed.count(-3)), 3*observed.count(-3)]
        learned = reward(choose([max(x, 0) for x in fitted]))
        bayes = [reward(choose([mass[i]*NOISE[i][q]+mass[i+1]*NOISE[i+1][q]
                                for q in range(5)])) for i in (0, 2)]
        for i, swap in product(range(4), range(2)):
            j = i ^ swap
            row = scores[2*i+swap]
            row[0] += mass[i]*bayes[0][j]
            row[1] += mass[i]*bayes[i//2][j]
            row[2] += mass[i]*learned[j]
            row[3] += mass[i]*int(min(fitted) < 0)
            row[4] += mass[i]*sum(abs(n*p-40*v) for p, v in zip(NOISE[i], fitted, strict=True))
    return scores


def verify(details):
    for i, law in enumerate(NOISE):
        tally = [0]*7
        for q, s in product(range(-2, 3), range(-1, 2)):
            tally[s-q+3] += law[q+2]
        assert tuple(tally) == HISTORY[i]
    columns = "n old current mass blind oracle template informed learn negative l1".split()
    rows = {}
    for swap, filename in enumerate(("tests.csv", "controls.csv")):
        with (ROOT/filename).open(newline="") as stream:
            table = csv.reader(stream)
            assert next(table) == columns
            for (n, i), row in zip(product([0, 1, 2, 4, 8, 16, 32, 48], range(4)),
                                   table, strict=True):
                j = i ^ swap
                nums = tuple(map(int, row))
                assert nums[:4] == (n, i, j, 120**n)
                assert nums[4] == reward(DEFAULT)[j]*120**n
                assert nums[5] == reward(choose(NOISE[j]))[j]*120**n
                rows[n, 2*i+swap] = list(nums[6:])
    for n in sorted({key[0] for key in rows}):
        result = expected(n)
        if n <= 4:
            assert brute(n) == result
        for i, values in enumerate(result):
            assert rows[n, i] == values, (n, i)
        if details:
            print(n, "learned persistent",
                  [round(result[i][2]/120**(n+1), 6) for i in range(0, 8, 2)])
    print("656 verified", len(rows), "exact expectations including small full replays")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
