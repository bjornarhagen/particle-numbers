"""Intensity-system Taylor replay of three contacts, with timing geometry checks."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"replay632.py"
if not PATH.exists():
    PATH = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("intensity", PATH)
REPLAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPLAY)
W = math.sqrt(2)
NOMINAL = math.pi/W
HALF_ANGLE = W*.2


def geometrical(y, s, u, v, level):
    # Pairwise dot products of the three rotated impulses.
    x = y-s
    square = (x*x+y*y+level*level-2*x*y*math.cos(W*u)
              -2*y*level*math.cos(W*v)+2*x*level*math.cos(W*(u+v)))
    return math.sqrt(max(0., square))


def target(s, v):
    return (s+12*math.sin(W*(.2+abs(v)))/math.sin(HALF_ANGLE))/2


def limits(s, v):
    return geometrical(target(s, v), s, .4, v, 12), geometrical(12, s, -.4, v, 12)


def thresholds():
    cuts = []
    for sign in [1, 0]:
        cut = (limits(sign-1, 0.)[0]+limits(sign, 0.)[1])/2
        cuts.append(cut)
        for name in ("upper", "lower", "overlap"):
            lo, hi = 0., .1
            for _ in range(36):
                v = (lo+hi)/2
                left, right = limits(sign, v)[1], limits(sign-1, v)[0]
                ok = {"upper": left < cut, "lower": right > cut, "overlap": right > left}
                if ok[name]:
                    lo = v
                else:
                    hi = v
            print(sign, name, lo, hi)
    return cuts


class Experiment(REPLAY.Replay):
    def wait(self, c, p, dt):
        x, w, _ = REPLAY.advance(c, p, dt, self.rate)
        self.check(REPLAY.free(x, w)-REPLAY.free(c, p))
        return x, w

    @lru_cache(maxsize=None)
    def pair(self, j, s, offset, level):
        h = j/64
        c, p, _, _ = self.meet(1., 0., h, level-s, 0, True)
        c, p = self.wait(c, p, NOMINAL-h+.2*offset)
        c, p, _, _ = self.meet(c, p, h, level, 0, False)
        return c, p

    def measure(self, key, challenge, cuts):
        j, s, k, u5, site = key
        v, z = 0., 12.
        if challenge:
            z = 12*(0., .99, 1.01, .95, 1.05)[k-1]
        elif k:
            v = (.1 if abs(k) == 4 else 2**(abs(k)-7))*math.copysign(1, k)
        y = 4+4*site if site < 3 else target(s, v)
        approx = geometrical(y, s, .2*u5, v, z)
        if not challenge:
            lower, upper = limits(s, abs(v))
            assert lower-1e-11 <= approx <= upper+1e-11
        h = j/64
        c, p = self.pair(j, s, u5, y)
        c, p = self.wait(c, p, NOMINAL-h+v)
        before = REPLAY.free(c, p)
        c, p, ledger, _ = self.meet(c, p, h, z, 0, False)
        energy = REPLAY.free(c, p)
        score = math.hypot(p, (1-c)*(1+c)/W)/(2*h*.01)
        decision = 1 if score < cuts[0] else (-1 if score > cuts[1] else 0)
        late = REPLAY.free(*self.wait(c, p, 3.))
        return y, approx, score, decision, before, *ledger, energy, late


def verify(details):
    cuts = thresholds()
    low = Experiment(8)
    high = Experiment(16)
    for challenge in (False, True):
        if challenge:
            name, tag = "controls.csv", "code"
            keys = product([1, 4, 8], range(-1, 2), range(1, 6), [-2, 0, 2], range(3))
        else:
            name, tag = "tests.csv", "k"
            keys = product([1, 2, 4, 8, 16], range(-1, 2), range(-4, 5),
                           [-2, 0, 2], range(4))
        refine, gap = (0.,), (0.,)
        hits = Counter()
        with (ROOT/name).open(newline="") as stream:
            reader = csv.reader(stream)
            assert next(reader) == ("j s "+tag+" u5 site Y limit score answer before ref0 "
                                    "on off ref1 energy later").split()
            for key, row in zip(keys, reader, strict=True):
                assert tuple(map(int, row[:5])) == key
                saved = [int(x) if j == 3 else int(x)/1e12 for j, x in enumerate(row[5:])]
                a = low.measure(key, challenge, cuts)
                b = high.measure(key, challenge, cuts)
                for n, (x, y, z) in enumerate(zip(a, b, saved, strict=True)):
                    refine = max(refine, (abs(x-y), key, n))
                    gap = max(gap, (abs(y-z), key, n))
                if key[4] != 3 and (challenge or key[2] == 0):
                    hits[key[0]] += int(b[3] == key[1])
        if details:
            print(name, "refinement", refine, "cross", gap, "hits", hits)
        assert max(refine[0], gap[0]) < 1e-7
    for solver in (low, high):
        if details:
            print(solver.rate, "energy and angular errors", solver.energy, solver.angular)
        assert max(solver.energy, solver.angular) < 1e-8
    print("636 verified 1620 trials and 405 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
