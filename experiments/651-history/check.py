"""Taylor-series replay, nearest-code thresholds and conditional mass checks."""

import argparse
import csv
import importlib.util
from bisect import bisect_right
from functools import lru_cache
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET = HERE/"replay632.py"
if not TARGET.exists():
    TARGET = HERE.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay632", TARGET)
MODEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODEL)
STUDIES = [(0, j) for j in (1, 4, 8)]+[(m, 1) for m in range(1, 5)]
SIGN = (-1, 0, 1)
LEVELS = range(543, 844, 100)
DIFF = range(-3, 4)
WORDS = list(product(DIFF, repeat=2))
CODES = [8*now+past for now, past in WORDS]
CUTS = [a+b for a, b in zip(CODES, CODES[1:])]
MOVES = ((-1, -1, 0, -1, 0, 1, 1), (-1, -1, -1, 0, 1, 1, 1))


def lookup(value):
    return WORDS[bisect_right(CUTS, 16*value)]


def history(now, past):
    return MOVES[int(past not in (-2, 2))][now+3]


def stable(value, error):
    lo, hi = (bisect_right(CUTS, 16*w) for w in (value-error, value+error))
    votes = {history(*word) for word in WORDS[lo:hi+1]}
    return (next(iter(votes)) if len(votes) == 1 else None), WORDS[lo], WORDS[hi]


def digest(value, linear):
    now, old = lookup(value)
    blind = MOVES[1][now+3]
    parity = MOVES[old % 2][now+3]
    return (old, now, blind, parity, history(now, old), history(*lookup(linear)),
            stable(value, .02), stable(value, .07), stable(linear, .02))


class Replay(MODEL.Replay):
    @lru_cache(None)
    def kick(self, state, width, level, block):
        c, p, _, _ = self.meet(*state, width, level, int(block), True)
        return c, p

    @lru_cache(None)
    def travel(self, state, length):
        c, p, _ = MODEL.advance(*state, length, self.rate)
        self.check(MODEL.free(*state)-MODEL.free(c, p))
        return c, p

    def propagate(self, levels, mode, j):
        h = j/32
        state = (1., 0.)
        u = velocity = 0.

        def drift(shift, time):
            angle = sqrt(2)*time
            a, b = cos(angle), sin(angle)
            return (a*(u+shift)+b*velocity/sqrt(2)-shift,
                    a*velocity-sqrt(2)*b*(u+shift))

        for i, level in enumerate(levels):
            if i == 2 and mode == 1:
                state = (1., 0.)
                u = velocity = 0.
            earlier = i < 2
            block = earlier and mode == 2
            width = h*(.125 if earlier else 1.)
            state = self.kick(state, width, level, block)
            u, velocity = drift(0. if block else level*.01, width)
            if i < 3:
                duration = pi*sqrt(.5)-width
                if i == 2:
                    duration += (0., 0., 0., -.1, .1)[mode]
                state = self.travel(state, duration)
                u, velocity = drift(0., duration)
        return state[1]*(-50/h), velocity*(-50/h)


def mass(regime, d, s):
    # q=s−d. Use symmetry and group the two signs of the same magnitude.
    return ((6, 16, 1, 0, 0), (24, 4, 4, 0, 0))[regime][abs(s-d)]


def old_mass(regime, d):
    return ((38, 23, 17, 1), (32, 32, 8, 4))[regime][abs(d)]


def upper_bounds():
    raw = pair = informed = parity = full = 0
    for x in range(243, 1144, 100):
        raw += max(sum(mass(r, (y-x)//100, s) for r in (0, 1)
                       for y in LEVELS if abs(y-x) <= 300) for s in SIGN)
    for d in DIFF:
        pair += max(sum(mass(r, d, s) for r in (0, 1)) for s in SIGN)
        for r in (0, 1):
            assert sum(mass(r, d, s) for s in SIGN) == old_mass(r, d)
            informed += max(mass(r, d, s) for s in SIGN)
        for group in ((-2, 0, 2), (-3, -1, 1, 3)):
            parity += max(sum(mass(r, d, s)*old_mass(r, o)
                              for r in (0, 1) for o in group) for s in SIGN)
            for o in group:
                full += max(sum(mass(r, d, s)*old_mass(r, o) for r in (0, 1))
                            for s in SIGN)
    return raw*480, 460800//3, pair*1920, informed*1920, parity*16, full*16


def aggregate(groups, d, o, flags):
    _, _, blind, parity, full, linear, little, large, _ = flags
    safe2, lo, hi = little
    recovered = lo == hi == (d, o)
    for (past, now), counts in groups.items():
        votes = (MOVES[1][d+3], MOVES[now][d+3], history(d, o), linear,
                 blind, parity, full, safe2, large[0])
        for label in SIGN:
            weight = old_mass(past, o)*mass(now, d, label)
            counts[0] += weight
            counts[-1] += weight*recovered
            for index, vote in enumerate(votes, 1):
                if vote == label:
                    counts[index] += weight


def records(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for row in rows:
            assert len(row) == len(header.split())
            yield tuple(map(int, row))


def verify(details):
    low, high = Replay(8), Replay(16)
    rows = records("tests", "mode j oldY Y o d linear D old now blind parity history")
    summary = records("controls", "mode j prior current total baseline informed arithmetic linear "
                      "blind parity history safe02 safe07 pair02")
    gap = change = 0.
    bounds = upper_bounds()
    if details:
        print("X Y pair informed parity full optima of 460800", bounds)
    for mode, j in STUDIES:
        groups = {key: [0]*11 for key in product(range(2), repeat=2)}
        wave_pairs = linear_pairs = 0
        worst = 0.
        for old, y, o, d in product(LEVELS, LEVELS, DIFF, DIFF):
            saved = next(rows)
            assert saved[:6] == (mode, j, old, y, o, d)
            a, b = old/100, y/100
            inputs = (a-o, a, b-d, b)
            rough = low.propagate(inputs, mode, j)
            accurate = high.propagate(inputs, mode, j)
            stored = (saved[7]*1e-12, saved[6]*1e-12)
            gap = max(gap, *(abs(x-z) for x, z in zip(stored, accurate)))
            change = max(change, *(abs(x-z) for x, z in zip(rough, accurate)))
            answer = digest(*accurate)
            assert max(gap, change) < 1e-7, (saved, rough, accurate)
            assert answer[:5] == saved[8:] and answer == digest(*rough) == digest(*stored), (
                saved, rough, accurate)
            aggregate(groups, d, o, answer)
            wave_pairs += answer[6][1] == answer[6][2] == (d, o)
            linear_pairs += answer[8][1] == answer[8][2] == (d, o)
            worst = max(worst, abs(accurate[0]-d-o/8))
        for (past, now), values in groups.items():
            want = (mode, j, past, now, *values)
            got = next(summary)
            assert got == want and got[4] == 230400, (got, want)
        same = list(map(sum, zip(groups[0, 0], groups[1, 1])))
        assert (same[1], same[2], same[3]) == (bounds[2], bounds[3], bounds[-1])
        if details:
            wrong = groups[0, 1][7]+groups[1, 0][7]
            print("Mode j", mode, j, "distortion", worst, "pair recovery", wave_pairs,
                  linear_pairs, "same", same, "crossed", wrong)
    assert next(rows, None) is next(summary, None) is None
    residual = max(low.energy, high.energy, low.angular, high.angular)
    assert residual < 1e-8, residual
    if details:
        print("Max gap refinement invariant", gap, change, residual)
    print("651 verified 5488 trajectories and 28 weighted summaries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
