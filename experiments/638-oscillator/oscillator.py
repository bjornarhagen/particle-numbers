"""Three fixed response models and common readers on held-out launches."""

import cmath
import csv
import importlib.util
import math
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
DELTA = .01
W = math.sqrt(2)
HALF = math.pi / W
OFFSETS = [(0, 0), (-.35, 0), (.35, 0), (-.54, 0), (.54, 0),
           (-.59, 0), (.59, 0), (0, -.03), (0, .03), (HALF, 0)]
LOW = (11 + 12*math.cos(.4/W))/2
HIGH = (12 + 13*math.cos(.4/W))/2
HEADER = "m j k y s".split() + [
    model+name for model in ("impulse", "linear", "wave")
    for name in ("D", "B", "F", "R", "Code")]


def cases(controls):
    settings = (range(1, 6), (2, 8, 32), range(3)) if controls else (
        (0,), (1, 2, 4, 8, 16, 32), range(10))
    return product(*settings, range(417, 1118, 100), (-1, 0, 1))


def decisions(d, b, f, r):
    def radial(x):
        return int(x < LOW) - int(x > HIGH)
    direction = int(d > .5) - int(d < -.5)
    return (1000*(1+direction) + 100*int(b > 1/W)
            + 10*(1+radial(f)) + 1+radial(r))


def read(z, b, r):
    values = z.real, b, abs(12-z), r
    return (*values, decisions(*values))


def ordinary(x, y, h, d, e):
    # The first two models only differ in the shape of one force.
    pair = y + x*cmath.exp(1j*W*d)
    triple = 12 + pair*cmath.exp(1j*W*e)
    a = W*h/2
    factor = cmath.exp(1j*a)*math.sin(a)/a
    return (read(pair, abs(pair), abs(triple))
            + read(factor*pair, abs(factor*pair), abs(factor*triple)))


class Waves:
    def __init__(self, rate):
        self.solver = SOURCE.Simulation(rate)

    def fly(self, state, duration):
        next_state = SOURCE.observer(*state, duration, self.solver.rate)
        self.solver.balance(SOURCE.energy(*state)-SOURCE.energy(*next_state))
        return next_state

    @lru_cache(maxsize=None)
    def first(self, x, h, blocked):
        return self.solver.contact(1., 0., DELTA*x, h, .31, g=int(not blocked))[:2]

    @lru_cache(maxsize=None)
    def pair(self, x, y, h, d, blocked, reset):
        state = self.fly(self.first(x, h, blocked), d-h)
        if reset:
            state = (1., 0.)
        return self.solver.contact(*state, DELTA*y, h, 1.2)[:2]

    @lru_cache(maxsize=None)
    def response(self, x, y, h, d, e, blocked, reset):
        state = self.pair(x, y, h, d, blocked, reset)
        c, p = state
        z = -complex(p, W*(c-1))/(2*h*DELTA)
        before = self.fly(state, e-h)
        last = self.solver.contact(*before, 12*DELTA, h, -1.6)[:2]
        return read(z, *(math.sqrt(SOURCE.energy(*point)/2)/(h*DELTA)
                         for point in (state, last)))


def run(rate):
    waves = Waves(rate)
    tables = []
    for control in (False, True):
        table = {}
        for key in cases(control):
            m, j, k, y, s = key
            x = (y-100*(m-4 if m >= 3 else s))/100
            h = j/96
            d, e = (HALF+t for t in OFFSETS[k])
            simple = ordinary(0 if m in (1, 2) else x, y/100, h, d, e)
            full = waves.response(x, y/100, h, d, e, m == 1, m == 2)
            table[key] = simple+full
        tables.append(table)
    print(rate, "energy", waves.solver.worst, flush=True)
    assert waves.solver.worst < 1e-8
    return tables


def save(name, low, high):
    worst = max((abs(a-b), key, col) for key in high
                for col, (a, b) in enumerate(zip(low[key], high[key], strict=True)))
    print(name, len(high), "refinement", worst)
    assert worst[0] < 1e-7
    with (ROOT / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        for key, scores in high.items():
            out = [value if i % 5 == 4 else round(value*10**12)
                   for i, value in enumerate(scores)]
            for i in (0, 5, 10):
                assert decisions(*(v/1e12 for v in out[i:i+4])) == out[i+4]
            writer.writerow((*key, *out))


if __name__ == "__main__":
    coarse = run(256)
    fine = run(512)
    for file, a, b in zip(("tests.csv", "controls.csv"), coarse, fine, strict=True):
        save(file, a, b)
