"""Paired regime paths with causal predictions and fresh-query scoring."""

import csv
import random
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LAWS = (((1, 16, 6, 16, 1), (4, 4, 24, 4, 4)),
        ((2, 12, 12, 12, 2), (3, 8, 18, 8, 3)))
LABELS = (-1, 0, 1)
RULES = range(12)


def vote(policy, d):
    if policy == 1 and abs(d) <= 1:
        return int(d == 0)
    z = d+(.625 if policy == 2 else 0.)
    return int(z > .5)-int(z < -.5)


def table(law):
    return [sum(weight for q, weight in enumerate(law, -2) for s in LABELS
                if vote(policy, s-q) == s) for policy in (0, 1, 2)]


def frequencies(law):
    return [sum(law[s-d+2] for s in LABELS if -2 <= s-d <= 2) for d in range(4)]


HITS = [[table(law) for law in arm] for arm in LAWS]
WEIGHTS = [frequencies(law) for law in LAWS[0]]


def noise(law, index):
    for q, w in enumerate(law, -2):
        if index < w:
            return q
        index -= w
    raise ValueError(index)


def shift(m):
    assert -1 <= m <= 1 and m != .125
    return 2 if m > .125 else 0


class Memory:
    def __init__(self):
        self.priors = {h: (1, 1) for h in (2, 10, 0)}
        self.parity = self.signed = 0.
        self.discrete = {31: 0, 255: 0}

    def choose(self, other):
        choices = [int(a > 2*b) for a, b in self.priors.values()]
        shifted = [shift(x) for x in (self.parity, self.signed, other.parity)]
        return (*choices, int(self.parity > .125), *shifted,
                *(shift(i/n) for n, i in self.discrete.items()))

    def update(self, d):
        for h, (a, b) in self.priors.items():
            u = a*WEIGHTS[0][abs(d)]
            v = b*WEIGHTS[1][abs(d)]
            self.priors[h] = ((100-h)*u+h*v, h*u+(100-h)*v) if h else (u, v)
        bit = -1 if d % 2 else 1
        self.parity = .95*self.parity+.05*bit
        self.signed = .95*self.signed+.05*d/3
        for size, old in self.discrete.items():
            self.discrete[size] = (19*old+size*bit+10)//20


def actions(state, control, arm, regime, hazard):
    # Only the benchmark oracle uses the regime. Only the matched
    # probability reader additionally knows the true hazard.
    choices = state.choose(control)
    oracle = int(arm == 0 and regime == 0)
    matched = 0 if arm or hazard == 50 else choices[(2, 10, 0).index(hazard)]
    return 0, oracle, matched, *choices


def matrix():
    return [[0]*5 for _ in RULES]


def run(arm, hazard, seed, ages):
    rng = random.Random(seed)
    memories = [Memory(), Memory()]
    totals = matrix()
    start_a = 0
    last = None
    for t in range(512):
        if rng.randrange(100) < hazard and t:
            start_a ^= 1
            last = t
        group = 0 if last is None else 1+(t > last)+(t-last >= 8)+(t-last >= 32)
        y = 431+100*rng.randrange(8)
        s = rng.randrange(3)-1
        index = rng.randrange(40)
        left, right = memories[start_a], memories[1-start_a]
        first = actions(left, right, arm, 0, hazard)
        second = actions(right, left, arm, 1, hazard)
        x1, x2 = (y+100*(noise(law, index)-s) for law in LAWS[arm])
        d1, d2 = (y-x1)//100, (y-x2)//100
        for i, (p, q) in enumerate(zip(first, second, strict=True)):
            actual = int(vote(p, d1) == s)+int(vote(q, d2) == s)
            expected = HITS[arm][0][p]+HITS[arm][1][q]
            for row in (totals[i], ages[group][i]):
                row[0] += 2
                row[1] += int(p != 0)
                row[2] += int(q != 0)
                row[3] += actual
                row[4] += expected
        left.update(d1)
        right.update(d2)
    return totals


def main():
    with ((ROOT/"tests.csv").open("w", newline="") as paths,
          (ROOT/"controls.csv").open("w", newline="") as groups):
        tests, controls = (csv.writer(f, lineterminator="\n") for f in (paths, groups))
        for writer, name in ((tests, "seed"), (controls, "age")):
            writer.writerow(("arm H "+name+" rule cases onA onB hits expected").split())
        for arm, hazard in product((0, 1), (0, 2, 10, 50)):
            ages = [matrix() for _ in range(5)]
            for seed in range(653101, 653165):
                rows = run(arm, hazard, seed, ages)
                for i, row in enumerate(rows):
                    tests.writerow((arm, hazard, seed, i, *row))
            for age, rows in enumerate(ages):
                for i, row in enumerate(rows):
                    controls.writerow((arm, hazard, age, i, *row))
            print(arm, hazard, "paired paths complete", flush=True)


if __name__ == "__main__":
    main()
