"""Unforced memory rotation with period skipping, then two fresh contacts."""

import csv
import importlib.util
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
OMEGA = sqrt(2)
T = pi/OMEGA
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
LEVELS = (563, 763, 963), (583, 783, 983)
WIDTHS = [(0, 1), (0, 4), (0, 16)]+[(m, 4) for m in range(1, 9)]
S = 10**12


def excess(state):
    # Average (1+sqrt(2) r sin(theta))^(-1/2) over a full turn.
    a2 = 4*M.energy(*state)
    assert a2 < .001
    return 2*T*sum(comb(4*k, 2*k)*comb(2*k, k)*(a2/64)**k for k in range(1, 7))


def read(d):
    return int(d > .5)-int(d < -.5)


def labels(d):
    answers = [read(d)]
    for radius in (.02, .11):
        lo, hi = read(d-radius), read(d+radius)
        answers.append(lo if lo == hi else 9)
    return tuple(answers)


def settings(m, j):
    h = j/128
    b = .4*h
    factor = {5: .8, 6: 1.25, 7: .5, 8: 1.5}.get(m, 1.)
    n = 3 if m == 2 else round(factor/(54*(.01*b)**2))
    offset = {3: -.3, 4: .3}.get(m, 0.)
    return h, b, n, offset


def sinc(angle):
    return sin(angle)/angle


class Solver:
    def __init__(self, rate):
        self.model = M.Simulation(rate)
        self.direct = 0.

    @lru_cache(maxsize=None)
    def pulse(self, state, level, duration):
        return self.model.contact(*state, level/10000, duration, .21)[:2]

    @lru_cache(maxsize=None)
    def free(self, state, seconds):
        assert seconds > 0.
        out = M.observer(*state, seconds, self.model.rate)
        self.model.balance(M.energy(*out)-M.energy(*state))
        return out

    def pair(self, state, y, difference, width):
        first = self.pulse(state, y-100*difference, width)
        return self.pulse(self.free(first, T-width), y, width)

    def run(self, key):
        m, j, old_y, y, o, d = key
        h, b, n, e = settings(m, j)
        old = self.pair((1., 0.), old_y, o, b)
        delta = excess(old)
        gap = T+e-b-(n-1)*delta
        start = self.free(old, gap)
        if m == 1:
            start = (1., 0.)
        response = self.pair(start, y, d, h)
        score = -50*response[1]/h
        if m == 2:
            unskipped = self.free(old, (2*n-1)*T-b)
            full = self.pair(unskipped, y, d, h)
            self.direct = max(self.direct, abs(score+50*full[1]/h))
            assert labels(score) == labels(-50*full[1]/h)
        limit = d
        linear = d*sinc(OMEGA*h)
        if m != 1:
            limit += .4*o*cos(OMEGA*e-3*pi*(.01*b*o)**2*n)
            linear += .4*o*sinc(OMEGA*b/2)*cos(OMEGA*(e+h-b/2))
        return n, delta, gap, limit, linear, score


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def distribution(law, d, s):
    q = s-d
    return LAWS[law][q+2] if -2 <= q <= 2 else 0


def main():
    low, high = Solver(256), Solver(512)
    worst = (0.,)
    tests = []
    controls = defaultdict(lambda: [0]*7)
    for (m, j), old, y, o, d in product(WIDTHS, *LEVELS, range(-3, 4), range(-3, 4)):
        key = m, j, old, y, o, d
        a, b = low.run(key), high.run(key)
        for i, (coarse, fine) in enumerate(zip(a, b, strict=True)):
            worst = max(worst, (abs(coarse-fine), key, i))
        n, delta, gap, limit, linear, score = b
        results = labels(score)
        assert labels(a[-1]) == results == labels(round(score*S)/S), key
        assert read(limit) == read(round(limit*S)/S) and read(linear) == read(round(linear*S)/S)
        tests.append((*key, n, round(delta*10**15), round(gap*S), round(limit*S),
                      round(linear*S), round(score*S), results[0]))
        choices = read(d), read(limit), read(linear), *results
        for p, c in product((0, 1), repeat=2):
            row = controls[m, j, p, c]
            mass = sum(distribution(p, o, label) for label in range(-1, 2))
            row[0] += mass*sum(distribution(c, d, label) for label in range(-1, 2))
            for i, label in enumerate(choices, start=1):
                if label != 9:
                    row[i] += mass*distribution(c, d, label)
    assert len(tests) == 4851 and len(controls) == 44
    print("652 refinement", worst)
    assert worst[0] < 1e-7
    for grid in (low, high):
        print("rate energy direct", grid.model.rate, grid.model.worst, grid.direct)
        assert grid.model.worst < 1e-8 and grid.direct < 1e-7
    assert all(vals[0] == 9*120**2 for vals in controls.values())
    write("tests.csv", "m j oldY Y o d N excess gap limit linear D answer", tests)
    write("controls.csv", "m j prior current total blind limit linear wave safe02 safe11",
          ((*key, *values) for key, values in sorted(controls.items())))


if __name__ == "__main__":
    main()
