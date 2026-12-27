"""Enumerate exact classification bounds, then read fresh wave releases."""

import csv
import importlib.util
import math
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "source632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", PATH)
SOURCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOURCE)
ALPHABETS = ((-5, 5), (-7, -1, 1, 7))
T = math.pi/math.sqrt(2)
H = 1/32


def parity(k):
    return 0 if k % 2 else 1 if k > 0 else -1


def exact(a, common, n):
    alphabet = ALPHABETS[a]
    bins = [defaultdict(Counter) for _ in range(5)]
    total = cuts = odd = 0
    for noise in product(alphabet, repeat=1 if common else n):
        for s in (-1, 0, 1):
            history = tuple(q-5*s for q in (noise*n if common else noise))
            target = -sum(history)
            score_bins = [(2*r*target+5*n)//(10*n) for r in (10, 5, 2)]
            for bucket, value in zip(bins, (history, target, *score_bins), strict=True):
                bucket[value][s] += 1
            total += 1
            cuts += s == (int(2*target > 5*n)-int(2*target < -5*n))
            odd += s == parity((2*target+5)//10)
    optimal = [sum(max(labels.values()) for labels in bucket.values()) for bucket in bins]
    reader = {d: min(s for s in labels if labels[s] == max(labels.values()))
              for d, labels in bins[1].items()}
    return (total, cuts, odd, *optimal), reader


def inputs(a, y, s, word, n):
    alphabet = ALPHABETS[a]
    for _ in range(n):
        word, index = divmod(word, len(alphabet))
        yield y-100*s+20*alphabet[index]


def read(score, a, n, reader):
    step = 1 if a else 5
    lattice = step*math.floor(5*n*score/step+.5)
    return (int(score > .5)-int(score < -.5), parity(math.floor(n*score+.5)),
            reader.get(lattice, 9))


class Grid:
    def __init__(self, rate):
        self.sim = SOURCE.Simulation(rate)

    @lru_cache(maxsize=None)
    def pulse(self, state, level, width, free):
        c, p = self.sim.contact(*state, level/10000, width, -.39)[:2]
        if not free:
            return c, p
        energy = SOURCE.energy(c, p)
        state = SOURCE.observer(c, p, free, self.sim.rate)
        self.sim.balance(SOURCE.energy(*state)-energy)
        return state

    def measure(self, levels, y):
        n = len(levels)
        state = (1., 0.)
        for i, level in enumerate(levels):
            gap = (T if i == n-1 else 2*T)-H/n
            state = self.pulse(state, level, H/n, gap)
        return -self.pulse(state, y, H, 0.)[1]/(.02*H)


def run(rate, readers):
    grid = Grid(rate)
    rows = {}
    for a, n in ((0, 7), (1, 3)):
        table = readers[a, 0, n]
        for y, s, word in product(range(531, 832, 100), (-1, 0, 1),
                                  range(len(ALPHABETS[a])**n)):
            levels = tuple(inputs(a, y, s, word, n))
            target, remainder = divmod(n*y-sum(levels), 20)
            assert not remainder
            score = grid.measure(levels, y)
            rows[a, y, s, word] = n, target, score, *read(score, a, n, table)
    print(rate, "balance", grid.sim.worst)
    assert grid.sim.worst < 1e-8
    return rows


def main():
    readers = {}
    with (ROOT/"controls.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("a c n total cuts parity allInputs exact tenth fifth half".split())
        for key in product(range(2), range(2), (1, 3, 5, 7)):
            counts, readers[key] = exact(*key)
            writer.writerow((*key, *counts))
    low, high = run(256, readers), run(512, readers)
    worst = max((abs(low[k][2]-high[k][2]), k) for k in low)
    print(len(high), "refinement", worst)
    assert worst[0] < 1e-7
    with (ROOT/"tests.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("a y s word n target wave cuts parity tuned".split())
        for key, (n, target, score, *labels) in high.items():
            saved = round(score*1e12)
            a = key[0]
            assert tuple(labels) == low[key][3:]
            assert read(saved/1e12, a, n, readers[a, 0, n]) == tuple(labels)
            writer.writerow((*key, n, target, saved, *labels))


if __name__ == "__main__":
    main()
