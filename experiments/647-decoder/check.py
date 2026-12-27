"""Convolve noise counts, intersect input supports and replay wave trials."""

import argparse
import csv
import importlib.util
import math
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "replay632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "check.py"
SPEC = importlib.util.spec_from_file_location("replay632", PATH)
REPLAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPLAY)
W = math.tau/math.sqrt(2)
LABELS = tuple(range(-1, 2))


def nearest(value):
    return math.floor(value+Fraction(1, 2))


def cuts(d):
    return 0 if abs(d) <= .5 else 1 if d > 0 else -1


def parity(d, n):
    i = nearest(d*n)
    if i % 2:
        return 0
    return -1 if i <= 0 else 1


def count(a, shared, n):
    symbols = {q for q in range(-7, 8) if abs(q) in ((1, 7) if a else (5,))}
    copies = 1 if shared else n
    sums = Counter({0: 1})
    for _ in range(copies):
        next_sums = Counter()
        for u, weight in sums.items():
            for q in symbols:
                next_sums[u+q] += weight
        sums = next_sums
    full = 0
    supports = [{5*s-q for q in symbols} for s in LABELS]
    for size in (1, 2, 3):
        for group in combinations(supports, size):
            full += (-1)**(size+1)*len(set.intersection(*group))**copies

    total = ok = odd = 0
    exact = defaultdict(lambda: [0]*3)
    for s in LABELS:
        for u, weight in sums.items():
            d = s-Fraction(u, 5*copies)
            exact[d][s+1] += weight
            total += weight
            if cuts(d) == s:
                ok += weight
            if parity(d, n) == s:
                odd += weight

    def limited(width):
        groups = defaultdict(lambda: [0]*3)
        for d, counts in exact.items():
            slot = nearest(d/width)
            for i, k in enumerate(counts):
                groups[slot][i] += k
        return sum(max(group) for group in groups.values())

    best = sum(max(group) for group in exact.values())
    smaller = tuple(limited(Fraction(w, 10)) for w in (1, 2, 5))
    table = {d: group.index(max(group))-1 for d, group in exact.items()}
    return (total, ok, odd, full, best, *smaller), table


def load(name, header, keys):
    out = {}
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for row, key in zip(reader, keys, strict=True):
            assert len(row) == len(header.split())
            assert tuple(map(int, row[:len(key)])) == key
            out[key] = tuple(map(int, row[len(key):]))
    return out


def levels(a, y, s, k):
    bits = format(k, "06b" if a else "07b")[::-1]
    if not a:
        return [y-100*s+(100 if b == "1" else -100) for b in bits]
    shifts = {"00": -140, "10": -20, "01": 20, "11": 140}
    return [y-100*s+shifts[bits[i:i+2]] for i in (0, 2, 4)]


class Wave(REPLAY.Replay):
    @lru_cache(maxsize=None)
    def add(self, state, gap, length, level):
        c, p = state
        if gap:
            c, p, _ = REPLAY.advance(c, p, gap, self.rate)
            self.check(REPLAY.free(c, p)-REPLAY.free(*state))
        return self.meet(c, p, length, level/100, 0, False)[:2]

    def run_row(self, earlier, y):
        duration = 1/(32*len(earlier))
        state = (1., 0.)
        for i, level in enumerate(earlier):
            state = self.add(state, W-duration if i else 0., duration, level)
        _, p = self.add(state, W/2-duration, 1/32, y)
        return -1600*p


def rows():
    for a, words in enumerate((128, 64)):
        for i, s, k in product(range(5, 9), LABELS, range(words)):
            yield a, i*100+31, s, k


def verify(details):
    controls = load("controls.csv", "a c n total cuts parity allInputs exact tenth fifth half",
                    product(range(2), range(2), range(1, 8, 2)))
    maps = {}
    for key, expected in controls.items():
        counts, maps[key] = count(*key)
        assert counts == expected
        if details:
            print(key, counts)
    cases = load("tests.csv", "a y s word n target wave cuts parity tuned", rows())
    solvers = Wave(8), Wave(16)
    refinement = replay = 0.
    tallies = Counter()
    worst = [0., 0.]
    for key in reversed(cases):
        a, y, s, word = key
        n, target, saved, *labels = cases[key]
        xs = levels(*key)
        assert n == len(xs)
        d = sum(Fraction(y-x, 100*n) for x in xs)
        assert 5*n*d == target
        coarse, fine = (method.run_row(xs, y) for method in solvers)
        value = Fraction(saved, 10**12)
        refinement = max(refinement, abs(coarse-fine))
        replay = max(replay, abs(fine-value))
        size = (5 if a else 1)*n
        for score in (coarse, fine, value):
            slot = Fraction(nearest(size*score), size)
            tuned = maps[a, 0, n].get(slot, 9)
            assert labels == [cuts(score), parity(score, n), tuned]
        worst[a] = max(worst[a], float(abs(value-d)))
        tallies[a, "lattice fragile"] += (abs(value-d)+Fraction(1, 50))*size >= .5
        for tag, guess in zip(("cuts", "parity", "tuned"), labels):
            tallies[a, tag] += guess == s
        tallies[a, "cuts changed"] += cuts(d) != labels[0]
        tallies[a, "parity changed"] += parity(d, n) != labels[1]
    if details:
        print("score deviation", worst, tallies)
    balance = max(max(solver.energy, solver.angular) for solver in solvers)
    assert max(refinement, replay) < 1e-7 and balance < 1e-8
    print("647 verified", len(cases), "launches and", len(controls), "counts",
          "refinement", refinement, "replay", replay, "balance", balance)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
