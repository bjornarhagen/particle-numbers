"""Independent exact-integer replay from signed evidence and path quantiles."""

import argparse
import csv
import random
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HAZARDS = (0, 2, 10, 50)
SEEDS = range(653101, 653165)
CDF = (((1, 17, 23, 39), (4, 8, 32, 36)),
       ((2, 14, 26, 38), (3, 11, 29, 37)))
BASE = (-1, -1, -1, 0, 1, 1, 1)
FULL = (-1, -1, 0, 1, 0, 1, 1)
AFFINE = (-1, -1, 0, 1, 1, 1, 1)
DENOMINATORS = (31, 255)


def samples(seed):
    # randrange stops are powers of two or bounded integers. Recover
    # its rejected words directly from the generator.
    rng = random.Random(seed)

    def draw(k):
        while True:
            u = rng.getrandbits(k.bit_length())
            if u < k:
                return u

    return [(draw(100), draw(8), draw(3)-1, draw(40)) for _ in range(512)]


def pointer(code, size, z):
    signal = size*(16*z+7)+8*code
    assert abs(signal) != 8*size and abs(code) <= size
    value = -1 if signal < -8*size else 1 if signal > 8*size else 0
    answer = AFFINE if 8*code > size else BASE
    assert value == answer[z+3]
    return answer


def choose(value):
    return FULL if value else BASE


class Reader:
    def __init__(self):
        self.size = 3
        self.m = self.signed = 0
        self.coarse = [0, 0]
        self.odds = [(0, 1)]*3

    def predictions(self, d, second, law, hazard, regime):
        policies = [choose(3*u > v) for u, v in self.odds]
        known = choose(not law and not regime)
        best = BASE if law else dict(zip(HAZARDS, [*policies, BASE]))[hazard]
        yield BASE
        yield known
        yield best
        yield policies[1]
        yield policies[2]
        yield policies[0]
        yield choose(8*self.m > self.size)
        for x in (self.m, self.signed, second.m):
            yield pointer(x, self.size, d)
        for x, units in zip(self.coarse, DENOMINATORS):
            yield pointer(x, units, d)

    def update(self, d):
        # u/v is prior P(A)-P(B). Apply the likelihood then the
        # symmetric two-state transition, canceling common factors.
        total, difference = ((70, 6), (55, -9), (25, 9), (5, -3))[abs(d)]
        for i, ((u, v), (gain, scale)) in enumerate(zip(self.odds, ((1, 1), (24, 25), (4, 5)))):
            self.odds[i] = (gain*(u*total+v*difference), scale*(v*total+u*difference))
        bit = (-1)**abs(d)
        self.m = 19*self.m+bit*self.size
        self.signed = 19*self.signed+d*(self.size//3)
        self.size *= 20
        for i, size in enumerate(DENOMINATORS):
            u, fraction = divmod(19*self.coarse[i]+size*bit, 20)
            self.coarse[i] = u+int(fraction >= 10)


def targets(law):
    return [[i for i in range(-2, 3)
             for _ in range((edges+(40,))[i+2]-((0,)+edges)[i+2])]
            for edges in CDF[law]]


def counts():
    return [[0, 0, 0, 0, 0] for _ in range(12)]


def replay(noise, weights, paths, arm, hazard, events):
    states = Reader(), Reader()
    result = counts()
    same = 0
    age = None
    for t, (coin, _, s, z) in enumerate(events):
        if t and coin < hazard:
            same = 1-same
            age = 0
        elif age is not None:
            age += 1
        slot = 0 if age is None else 1 if age == 0 else 2 if age < 8 else 3 if age < 32 else 4
        ds = [s-noise[same ^ j][z] for j in range(2)]
        for j, state in enumerate(states):
            regime = same ^ j
            actions = state.predictions(ds[j], states[1-j], arm, hazard, regime)
            for k, code in enumerate(actions):
                hit = code[3+ds[j]] == s
                for table in (paths[slot], result):
                    row = table[k]
                    row[0] += 1
                    row[regime+1] += code != BASE
                    row[3] += hit
                    row[4] += weights[regime][code]
        for state, d in zip(states, ds):
            state.update(d)
    return result


def load(name, variable, options):
    out = {}
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ("arm H "+variable+" rule cases onA onB hits expected").split()
        keys = product(range(2), HAZARDS, options, range(12))
        for row, key in zip(reader, keys, strict=True):
            assert tuple(map(int, row[:4])) == key and len(row) == 9
            out[key] = list(map(int, row[4:]))
    return out


def verify(details):
    tests = load("tests.csv", "seed", SEEDS)
    controls = load("controls.csv", "age", range(5))
    streams = {seed: samples(seed) for seed in SEEDS}
    for arm, hazard in product(range(2), HAZARDS):
        noise = targets(arm)
        weights = [{policy: sum(policy[3+s-q] == s for s in (-1, 0, 1) for q in symbols)
                    for policy in (BASE, FULL, AFFINE)} for symbols in noise]
        paths = [counts() for _ in range(5)]
        for seed, events in streams.items():
            rows = replay(noise, weights, paths, arm, hazard, events)
            for k, row in enumerate(rows):
                assert row == tests[arm, hazard, seed, k], (arm, hazard, seed, k, row)
        for age, block in enumerate(paths):
            for k, row in enumerate(block):
                assert row == controls[arm, hazard, age, k]
        if details:
            for col, scale in ((3, 1), (4, 120)):
                print(arm, hazard, "actual" if col == 3 else "expected",
                      [round(sum(block[i][col] for block in paths)/(scale*65536), 6)
                       for i in range(12)])
    print("653 verified 6144 paired rows and 480 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
