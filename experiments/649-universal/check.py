"""Counts by sum convolution and support tests, trajectory replay by intensities."""

import argparse
import csv
import importlib.util
import math
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay632", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
LETTERS = ((-100, 100), (-140, -20, 20, 140))
ONE = (-1, 0, 1)
SCALE = 10**12


def nearest(x):
    return math.floor(x+Q(1, 2))


def exact():
    hist = defaultdict(Counter)
    for i, s in product(range(4), ONE):
        alphabet = LETTERS[i % 2]
        singles = {s-Q(q, 100) for q in alphabet}
        n = 1 if i >= 2 else 3
        sums = Counter({0: 1})
        for _ in range(n):
            combined = Counter()
            for value, count in sums.items():
                for t in singles:
                    combined[value+t] += count
            sums = combined
        for total, mass in sums.items():
            d = total/n
            for mode, grid in enumerate((30, 10, 5, 2)):
                hist[mode, (30//grid)*nearest(d*grid), 0, 0][i, s] += mass
        for t in singles:
            hist[4, int(t*30), 0, 0][i, s] = len(alphabet)**(n-1)
        for inputs in product(singles, repeat=3):
            if n == 3 or len(set(inputs)) == 1:
                hist[(5, *(int(z*30) for z in inputs))][i, s] = 1
    reader = {}
    with (ROOT/"controls.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == ("mode p q r oldM oldZ oldP newM newZ newP repOldM repOldZ repOldP "
                               "repNewM repNewZ repNewP lookup conflict").split()
        for key, row in zip(sorted(hist), table, strict=True):
            h = hist[key]
            possible = set(ONE)
            for i in (0, 1):
                best = max(h[i, s] for s in ONE)
                possible.intersection_update(s for s in ONE if h[i, s] == best)
            choice = max(ONE, key=lambda s: Q(h[0, s], 24)+Q(h[1, s], 192))
            vals = tuple(h[i, s] for i, s in product(range(4), ONE))
            assert tuple(map(int, row)) == (*key, *vals, choice, int(not possible))
            if key[0] in (0, 1):
                reader[key[0], Q(key[1], 30)] = choice
    return reader, len(hist)


def guesses(score, reader):
    def parity(i):
        if i % 2 == 1:
            return 0
        return 1 if i > 0 else -1

    k = nearest(15*score)
    return (0 if abs(score) <= .5 else (1 if score > 0 else -1),
            parity(nearest(3*score)), parity(k), reader.get((0, Q(k, 15)), 9),
            reader.get((1, Q(nearest(10*score), 10)), 9))


def check_choices(value, reader, s):
    labels = guesses(value, reader)
    # Every adjacent cell gives a different answer. An interval stays safe
    # precisely when it is contained in this one half-open cell.
    k = nearest(15*value)
    low, high = Q(2*k-1, 30), Q(2*k+1, 30)
    return (*labels, *(int(labels[2] == s and low <= value-r and value+r < high)
                      for r in [Q(1, 50), Q(1, 25)]))


class Wave(M.Replay):
    @lru_cache(maxsize=None)
    def add(self, state, delay, duration, level):
        c, p = state
        if delay:
            c, p, _ = M.advance(c, p, delay, self.rate)
            self.check(M.free(c, p)-M.free(*state))
        return self.meet(c, p, duration, level/100, 0, False)[:2]

    def run_case(self, m, levels, y):
        period = math.pi*math.sqrt(2)
        h = [1/32, 1/32, 1/8][m]
        delay = period+(.1 if m == 1 else 0.)-h/3
        state = (1., 0.)
        for idx, x in enumerate(levels):
            state = self.add(state, delay if idx else 0., h/3, x)
        c, p = self.add(state, period/2-h/3, h, y)
        return -p/(.02*h), (1-c)*math.sqrt(2)/(.02*h)


def keys():
    for m in range(3):
        for a, size in enumerate((8, 64)):
            for y, s, word in product((547, 647, 747, 847), ONE, range(size)):
                yield m, a, y, s, word


def verify(details):
    reader, groups = exact()
    solvers = Wave(8), Wave(16)
    refine = cross = 0.
    errors, spans, correct = Counter(), defaultdict(list), Counter()
    count = 0
    with (ROOT/"tests.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == ("m a y s word target D Q cuts three fifteen lookup "
                               "tenth safe2 safe4").split()
        for key, row in zip(keys(), table, strict=True):
            raw = tuple(map(int, row))
            assert raw[:5] == key
            m, a, y, s, word = key
            inputs = []
            for _ in range(3):
                word, j = divmod(word, len(LETTERS[a]))
                inputs.append(y-100*s+LETTERS[a][j])
            d = sum(Q(y-x, 300) for x in inputs)
            assert 15*d == raw[5]
            low, high = (solver.run_case(m, inputs, y) for solver in solvers)
            stored = tuple(Q(z, SCALE) for z in raw[6:8])
            for coarse, fine, saved in zip(low, high, stored, strict=True):
                refine = max(refine, abs(coarse-fine))
                cross = max(cross, abs(fine-saved))
            for score in (low[0], high[0], stored[0]):
                assert check_choices(score, reader, s) == raw[8:], key
            for tag, guess in enumerate(raw[8:13]):
                correct[m, a, tag] += guess == s
            errors[m, a] = max(errors[m, a], abs(d-high[0]))
            spans[m, y, d].append(high[1])
            count += 1
    if details:
        print("maximum score errors", errors)
        print("Q spread", [max(max(v)-min(v) for k, v in spans.items() if k[0] == m)
                           for m in range(3)])
        print("correct counts", sorted(correct.items()))
    balance = max(max(solver.energy, solver.angular) for solver in solvers)
    assert count == 2592 and max(refine, cross) < 1e-7 and balance < 1e-8
    print("649 verified", count, "cases,", groups, "cells, refinement replay balance",
          refine, cross, balance)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
