"""A third uniform wave to convert a distance from a reference to energy."""

import cmath
import csv
import importlib.util
import math
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"source632.py"
if not PATH.exists():
    PATH = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("direct", PATH)
DIRECT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(DIRECT)
OMEGA = math.sqrt(2)
HALF = math.pi/OMEGA
A = .4/OMEGA
T1 = (11+12*math.cos(A))/2
T2 = (12+13*math.cos(A))/2


def interval(s, eta):
    r = 12-s
    b = OMEGA*eta
    w = math.sin(b/2)
    lo = 12*math.cos(A+b)-s*math.cos(A)
    hi = math.sqrt(r*r+576*w*w+48*r*w*math.sin(2*A-b/2))
    return lo, hi


def tolerance(margin):
    left, right = 0., .1
    assert margin(left) > 0 > margin(right)
    for _ in range(42):
        middle = (left+right)/2
        if margin(middle) > 0:
            left = middle
        else:
            right = middle
    return (left+right)/2


class Run:
    def __init__(self, rate):
        self.sim = DIRECT.Simulation(rate)

    def gap(self, c, p, duration):
        x, w = DIRECT.observer(c, p, duration, self.sim.rate)
        self.sim.balance(DIRECT.energy(x, w)-DIRECT.energy(c, p))
        return x, w

    @lru_cache(maxsize=None)
    def first(self, h, x):
        return self.sim.contact(1., 0., .01*x, h, 0.)[:2]

    @lru_cache(maxsize=None)
    def pair(self, h, s, u, y):
        c, p = self.first(h, y-s)
        c, p = self.gap(c, p, HALF+u-h)
        return self.sim.contact(c, p, .01*y, h, math.pi/7)[:2]

    def observe(self, key, test):
        j, s, code, u5, site = key
        h, u = j/64, u5/5
        if test:
            v = math.copysign([0., 1/64, 1/32, 1/16, .1][abs(code)], code)
            level = 12
        else:
            v = 0.
            level = [0., 11.88, 12.12, 11.4, 12.6][code-1]
        y = [4, 8, 12, s/2+6*math.sin(A+OMEGA*abs(v))/math.sin(A)][site]
        state = self.pair(h, s, u, y)
        c, p = self.gap(*state, HALF+v-h)
        before = DIRECT.energy(c, p)
        c, p, ledger, _ = self.sim.contact(c, p, .01*level, h, -math.pi/5)
        energy = DIRECT.energy(c, p)
        later = DIRECT.energy(*self.gap(c, p, 3.))
        z = y-(y-s)*cmath.exp(1j*OMEGA*u)
        limit = abs(level-z*cmath.exp(1j*OMEGA*v))
        score = math.sqrt(energy/2)*100/h
        answer = int(score < T1)-int(score > T2)
        return y, limit, score, answer, before, *ledger, energy, later


def run(rate):
    grid = Run(rate)
    tests = {k: grid.observe(k, True) for k in
             product((1, 2, 4, 8, 16), (-1, 0, 1), range(-4, 5), (-2, 0, 2), range(4))}
    controls = {k: grid.observe(k, False) for k in
                product((1, 4, 8), (-1, 0, 1), range(1, 6), (-2, 0, 2), range(3))}
    print(rate, "peak energy discrepancy", grid.sim.worst, flush=True)
    assert grid.sim.worst < 1e-8
    return tests, controls


def save(name, label, low, high):
    worst = max((abs(a-b), key, i) for key in high
                for i, (a, b) in enumerate(zip(low[key], high[key], strict=True)))
    print(name, len(high), "refine", worst)
    assert worst[0] < 1e-7
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("j s "+label+" u5 site Y limit score answer before ref0 on "
                      "off ref1 energy later").split())
        for key, row in high.items():
            out.writerow((*key, *(v if j == 3 else round(v*10**12)
                                  for j, v in enumerate(row))))


if __name__ == "__main__":
    for sign, threshold in ((1, T1), (0, T2)):
        print(sign, "nominal upper", tolerance(lambda t: threshold-interval(sign, t)[1]),
              "nominal lower", tolerance(lambda t: interval(sign-1, t)[0]-threshold),
              "overlap", tolerance(lambda t: interval(sign-1, t)[0]-interval(sign, t)[1]))
    low, extra = run(256)
    tests, controls = run(512)
    save("tests.csv", "k", low, tests)
    save("controls.csv", "code", extra, controls)
