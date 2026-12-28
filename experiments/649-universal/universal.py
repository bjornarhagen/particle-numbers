"""One reader on both alphabets. Exact cells and physical holdout."""

import csv
import importlib.util
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import floor, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
SYMBOLS = ((-5, 5), (-7, -1, 1, 7))
T = pi/sqrt(2)
SCALE = 10**12


def write(file, headings, rows):
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headings.split())
        writer.writerows(rows)


def cells():
    counts = defaultdict(lambda: [0]*12)
    for repeat, a in product(range(2), range(2)):
        for draws in product(SYMBOLS[a], repeat=(1 if repeat else 3)):
            for s in (-1, 0, 1):
                full = tuple(30*s-6*q for q in (draws*3 if repeat else draws))
                d = sum(full)//3
                reduced = [w*((2*d+w)//(2*w)) for w in (3, 6, 15)]
                for mode, observation in enumerate((d, *reduced, full[0], full)):
                    key = (mode, *full) if mode == 5 else (mode, observation, 0, 0)
                    counts[key][repeat*6+a*3+s+1] += 1
    rows, reader = [], {}
    for key, row in sorted(counts.items()):
        old, new = row[:3], row[3:6]
        mixed = [8*x+y for x, y in zip(old, new, strict=True)]
        label = mixed.index(max(mixed))-1
        conflict = int(max(mixed) != 8*max(old)+max(new))
        rows.append((*key, *row, label, conflict))
        if key[0] <= 1:
            reader[key[:2]] = label
    write("controls.csv", "mode p q r oldM oldZ oldP newM newZ newP "
          "repOldM repOldZ repOldP repNewM repNewZ repNewP lookup conflict", rows)
    return reader


def classify(k):
    return 0 if k % 2 else (1 if k > 0 else -1)


def decide(score, reader):
    n = floor(15*score+.5)
    tenth = 3*floor(10*score+.5)
    return (int(score > .5)-int(score < -.5), classify(floor(3*score+.5)), classify(n),
            reader.get((0, 2*n), 9), reader.get((1, tenth), 9))


def safe(score, radius, label):
    return int(all(classify(i) == label for i in range(floor(15*(score-radius)+.5),
                                                        floor(15*(score+radius)+.5)+1)))


class Grid:
    def __init__(self, rate):
        self.solver = M.Simulation(rate)

    @lru_cache(maxsize=None)
    def contact(self, state, y, duration, gap):
        c, p = self.solver.contact(*state, y/10000, duration, .29)[:2]
        if not gap:
            return c, p
        end = M.observer(c, p, gap, self.solver.rate)
        self.solver.balance(M.energy(*end)-M.energy(c, p))
        return end

    def release(self, m, levels, y):
        h = 1/8 if m == 2 else 1/32
        spacing = 2*T+(.1 if m == 1 else 0.)
        state = (1., 0.)
        for x, interval in zip(levels, (spacing, spacing, T), strict=True):
            state = self.contact(state, x, h/3, interval-h/3)
        c, p = self.contact(state, y, h, 0.)
        return -50*p/h, -50*sqrt(2)*(c-1)/h


def main():
    reader = cells()
    low, high = Grid(256), Grid(512)
    rows, worst = [], (0.,)
    for m, a, y, s in product(range(3), range(2), range(547, 848, 100), (-1, 0, 1)):
        for k, reversed_draws in enumerate(product(SYMBOLS[a], repeat=3)):
            key = m, a, y, s, k
            xs = tuple(y-100*s+20*q for q in reversed(reversed_draws))
            t, rem = divmod(3*y-sum(xs), 20)
            assert rem == 0
            (u, v), (d, q) = (solver.release(m, xs, y) for solver in (low, high))
            worst = max(worst, (max(abs(u-d), abs(v-q)), key))
            saved = round(SCALE*d)
            choices = []
            for value in (u, d, saved/SCALE):
                choices.append((*decide(value, reader), safe(value, .02, s), safe(value, .04, s)))
            assert choices[0] == choices[1] == choices[2], key
            rows.append((*key, t, saved, round(SCALE*q), *choices[1]))
    balance = max(low.solver.worst, high.solver.worst)
    print("649 tests refinement balance", len(rows), worst, balance)
    assert len(rows) == 2592 and worst[0] < 1e-7 and balance < 1e-8
    write("tests.csv", "m a y s word target D Q cuts three fifteen lookup tenth safe2 safe4", rows)


if __name__ == "__main__":
    main()
