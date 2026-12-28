"""Independent replay by rejection-sampled inputs and direct action rewards."""

import argparse
import csv
from bisect import bisect_left, bisect_right
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parent
RATES = ((2, 200), (2, 200), (5, 150), (10, 300), (2, 200))
START = (667101, 667201, 667201, 667201, 669301)
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
GRID = tuple(i/128 for i in range(65))
KS = list(range(1, 33))+[40, 48, 64, 80, 96, 128, 160]
CLOSE = Counter()


def score(law, high):
    correct = 0
    for label, q in product((-1, 0, 1), range(-2, 3)):
        # Predict by the two shifts through fixed cuts.
        value = 4*(label-q)+3*high
        guess = (value > 2)-(value < -2)
        if guess == label:
            correct += LAWS[law][q+2]
    return correct


REWARD = [[score(law, high) for high in (0, 1)] for law in (0, 1)]


def sample(rng, size):
    while True:
        n = rng.getrandbits(size.bit_length())
        if n < size:
            return n


def streams(arm, j, seed):
    limits = [tuple(sum(row[:i]) for i in range(1, 5)) for row in LAWS]
    for initial in range(4):
        rng = Random(seed)
        fast, law = divmod(initial, 2)
        laws, obs = [], []
        for n in range(4096):
            change_group = sample(rng, 2048)
            change_law = sample(rng, 1000)
            sample(rng, 8)
            label = sample(rng, 3)-1
            choice = sample(rng, 40)
            if n > 0 and change_group < j:
                fast = 1-fast
            if n > 0 and change_law < RATES[arm][fast]:
                law = 1-law
            q = bisect_right(limits[law], choice)-2
            laws.append(law)
            obs.append(1-2*((label-q) & 1))
        yield laws, obs


def adaptive(obs, decimal=False):
    make = Decimal if decimal else float
    u = m = make(0)
    v = make(1)/25
    for x in obs:
        q = min(1, max(0, v*50-make(3)/2))
        leak = make(1)/5-make(3)/16*(3*q*q-2*q**3)
        m += make(x)/80-m*leak
        u += (x-u)/20
        v += (u*u-v)/500
        yield v-make(1)/25, m-make(1)/8


def calls(obs):
    cues = [0]
    actions = [0]
    for n, gap in enumerate(adaptive(obs[:-1]), 1):
        if min(map(abs, gap)) <= 1e-12:
            CLOSE["adaptive"] += 1
            with localcontext() as ctx:
                ctx.prec = 100
                old = gap
                gap = list(adaptive(obs[:n], True))[-1]
                assert min(map(abs, gap)) > Decimal("1e-50")
                CLOSE["adaptive changes"] += any((x > 0) != (y > 0)
                                                  for x, y in zip(old, gap, strict=True))
        cues.append(int(gap[0] > 0))
        actions.append(int(gap[1] > 0))
    return cues, actions


def classify(obs, k):
    # Use a different operation order from the driver. At a close cut,
    # evaluate the sum of weighted past signs as an exact rational.
    weight = k/320
    z = 0.
    result = [0]
    for n, x in enumerate(obs[:-1], 1):
        z += weight*(x-z)
        i = bisect_left(GRID, z)
        if ((i and z-GRID[i-1] <= 1e-12) or
                (i < len(GRID) and GRID[i]-z <= 1e-12)):
            g = Fraction(k, 320)
            a = 1-g
            value = sum(y*g*a**t for t, y in enumerate(reversed(obs[:n])))
            correct = bisect_left(GRID, value)
            CLOSE["fixed"] += 1
            CLOSE["exact ties"] += value*128 == round(value*128)
            CLOSE["rank changes"] += correct != i
            i = correct
        result.append(i)
    return result


def table(filename, header):
    with (ROOT/filename).open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == header.split()
        return [tuple(map(int, row)) for row in data]


def training():
    # Each rank contributes high actions on [0,rank). Subtract its
    # contribution at the upper endpoint and prefix-sum the arrays.
    hist = {k: [[[0]*66 for _ in range(2)] for _ in range(2)] for k in KS}
    counts = [[0, 0], [0, 0]]
    for seed in range(667101, 667117):
        for laws, obs in streams(0, 1, seed):
            cues, _ = calls(obs)
            for law, cue in zip(laws, cues, strict=True):
                counts[cue][law] += 1
            for k, bins in hist.items():
                for law, cue, rank in zip(laws, cues, classify(obs, k), strict=True):
                    bins[cue][law][rank] -= 1
    reference = table("controls.csv", "k cue t casesA casesB onA onB expected")
    scores = {}
    for entry, key in zip(reference, product(KS, range(2), range(66)), strict=True):
        k, cue, t = key
        high = [n+sum(row[:t+1]) for n, row in zip(counts[cue], hist[k][cue], strict=True)]
        total = sum((n-h)*r[0]+h*r[1] for n, h, r in zip(counts[cue], high, REWARD, strict=True))
        assert entry == (*key, *counts[cue], *high, total), key
        scores[key] = total

    def reward(values):
        k, a, b = values
        return scores[k, 0, a]+scores[k, 1, b]

    same = max(((k, t, t) for k, t in product(KS, range(66))), key=reward)
    both = max(product(KS, range(66), range(66)), key=reward)
    return same, both


def replay(arm, j, seed, chosen):
    rules = (0, 7, 11, 204, 900, 901)
    settings = [(-1, -1, -1)]*2+[(4, 65, 16), (4, 16, 16), *chosen]
    counts = [[0, 0, 0] for _ in rules]
    for laws, obs in streams(arm, j, seed):
        cues, active = calls(obs)
        filters = {k: classify(obs, k) for k in {values[0] for values in settings[2:]}}
        for row, rule, (k, f, s) in zip(counts, rules, settings, strict=True):
            if rule == 0:
                actions = [0]*len(laws)
            elif rule == 7:
                actions = active
            else:
                actions = [int(i > (f, s)[c]) for i, c in zip(filters[k], cues, strict=True)]
            assert actions[0] == 0
            for law, high in zip(laws, actions, strict=True):
                row[law] += high
                row[2] += REWARD[law][high]
    for rule, params, total in zip(rules, settings, counts, strict=True):
        yield arm, j, seed, rule, *params, 16384, *total


def verify(details):
    chosen = training()
    if details:
        print("calibration choices and close cuts", chosen, dict(CLOSE), flush=True)
    CLOSE.clear()
    header = "arm j seed rule k t0 t1 cases onA onB expected"
    tests = table("tests.csv", header)
    rows = (entry for arm, j in product(range(5), (1, 16))
            for seed in range(START[arm], START[arm]+16)
            for entry in replay(arm, j, seed, chosen))
    for observed, expected in zip(tests, rows, strict=True):
        assert observed == expected, (observed, expected)
    if details:
        print("test close cuts", dict(CLOSE))
    print("669 verified 5148 calibration rows and 960 frozen comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
