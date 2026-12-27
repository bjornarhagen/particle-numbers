"""Independent intensity evolution, piecewise linear flow and energy comparisons."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay", FILE)
MODEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODEL)
HALF = math.pi/math.sqrt(2)
S = 10**12
FRESH = tuple(400+100*i+3 for i in range(4))+tuple(900+100*i-3 for i in range(4))
LEVEL = math.sqrt(sum((n/3200)**2 for n in FRESH)/8)


def design(pilot):
    offsets = [(0, 0), (-2, 0), (2, 0), (-40, 0), (40, 0), (0, -40), (0, 40)]
    if pilot:
        it = product([1], offsets, range(400, 1201, 25), range(-1, 2), [0])
    else:
        offsets[1:3] = [(-1, 0), (1, 0), (-3, 0), (3, 0)]
        offsets += [(-2, -40), (2, 40), (-2, 40), (2, -40)]
        it = product([1, 7], offsets, FRESH, range(-1, 2), range(9))
    for j, (a, b), y, s, mode in it:
        yield j, a, b, y, s, mode


def inputs(key):
    j, a, b, y, s, mode = key
    if mode in (0, 2, 3, 4, 8):
        z = y/{0: 3200, 2: 6400, 3: 2400, 4: 1600, 8: 102400}[mode]
    elif mode == 7:
        z = FRESH[-1-FRESH.index(y)]/3200
    else:
        z = {1: 0., 5: 1/4, 6: LEVEL}[mode]
    return j/64, a/100, b/100, (y-100*s)/100, y/100, z


def energy_label(energy, h):
    threshold = 2*(h/100)**2
    if energy in (threshold, threshold/4):
        return 2
    if energy > threshold:
        return -1
    return int(energy > threshold/4)


def linear(h, u, v, x, y, z):
    # q=C-1 and p=C'. Oscillate about -I while the drive is on.
    q = p = 0.
    omega = math.sqrt(2)
    for seconds, intensity in ((h, x/100), (HALF+u-h, 0.), (h, y/100),
                               (HALF+v-h, 0.), (h, z/100)):
        cs, sn = math.cos(omega*seconds), math.sin(omega*seconds)
        w = q+intensity
        q, p = w*cs+p*sn/omega-intensity, p*cs-omega*w*sn
    return q*q+p*p/2


class Audit(MODEL.Replay):
    @lru_cache(maxsize=None)
    def gap(self, state, seconds):
        c, p, _ = MODEL.advance(*state, seconds, self.rate)
        self.check(MODEL.free(c, p)-MODEL.free(*state))
        return c, p

    @lru_cache(maxsize=None)
    def push(self, state, seconds, intensity):
        if intensity == 0:
            return self.gap(state, seconds), (0., 0., 0., 0.)
        c, p, ledger, _ = self.meet(*state, seconds, intensity, 0, False)
        return (c, p), ledger

    def observation(self, h, u, v, x, y, z):
        observer, _ = self.push((1., 0.), h, x)
        observer = self.gap(observer, HALF-h+u)
        pair, _ = self.push(observer, h, y)
        carried = self.gap(pair, HALF-h+v)
        result, ledger = self.push(carried, h, z)
        energy = MODEL.free(*result)
        exact = linear(h, u, v, x, y, z)
        direct = int(pair[1] < -h/100)-int(pair[1] > h/100)
        if abs(pair[1]) == h/100:
            direct = 2
        return (z, math.sqrt(energy/2)/(h/100), math.sqrt(exact/2)/(h/100),
                -pair[1]/(.02*h), energy_label(energy, h), energy_label(exact, h),
                direct, MODEL.free(*carried), *ledger, energy)


def verify(details):
    low, high = Audit(8), Audit(16)
    for name, pilot in (("tests.csv", True), ("controls.csv", False)):
        scores, outcomes = Counter(), Counter()
        refinement = cross = 0.
        margin = math.inf
        rounded, total = 0, 0
        with (ROOT/name).open(newline="") as stream:
            table = csv.reader(stream)
            assert next(table) == ("j u100 v100 y100 s mode Z R linear L answer simple "
                                   "direct before source on off outgoing E").split()
            for key, row in zip(design(pilot), table, strict=True):
                raw = tuple(map(int, row))
                assert raw[:6] == key
                stored = tuple(x if 4 <= i <= 6 else x/S for i, x in enumerate(raw[6:]))
                args = inputs(key)
                a, b = low.observation(*args), high.observation(*args)
                assert a[4:7] == b[4:7] == stored[4:7]
                for coarse, fine, expected in zip(a, b, stored, strict=True):
                    refinement = max(refinement, abs(coarse-fine))
                    cross = max(cross, abs(fine-expected))
                j, u, v, y, s, mode = key
                score, answer = b[1], b[4]
                gap = min(abs(score-1), abs(score-.5))
                margin = min(margin, gap)
                rounded += energy_label(stored[-1], args[0]) != answer
                block = (abs(u), abs(v)) if pilot else (j, mode)
                scores[block] += answer == s
                outcomes[block] += (b[5] == answer)
                total += 1
        if details:
            print(name, "refine cross margin rounding flips", refinement, cross, margin, rounded)
            print("Hits", sorted(scores.items()))
            print("Agreement with linear", sorted(outcomes.items()))
        assert total == (693 if pilot else 5616)
        assert refinement < 1e-7 and cross < 1e-7
        assert rounded == 0
    for solver in (low, high):
        if details:
            print(solver.rate, "energy angular", solver.energy, solver.angular)
        assert max(solver.energy, solver.angular) < 1e-8
    print("639 verified 693 pilot and 5616 fresh comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
