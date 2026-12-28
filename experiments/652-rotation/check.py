"""Replay by intensity equations and a stable quadrature for free flight."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay632", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
PERIOD = math.pi*math.sqrt(2)
S = 10**12


def schedule(m, j):
    h = F(j, 128)
    scales = [1, 1, 1, 1, 1, F(4, 5), F(5, 4), F(1, 2), F(3, 2)]
    n = round(scales[m]*31250/(27*h*h))
    offset = (.3 if m == 4 else (-.3 if m == 3 else 0.))
    return (3 if m == 2 else n), float(h), float(2*h/5), offset


def period_difference(x, p, count):
    # Average G(a)+G(-a)-2 over half the cycle, G(a)=1/sqrt(1+a).
    def positive_pair(a):
        root = math.sqrt(1-a*a)
        pair = 1/math.sqrt(1+a)+1/math.sqrt(1-a)
        return a*a*(4-2/(1+root))/((1-a*a)*(pair+2))

    amplitude = math.sqrt((1-x*x)**2+2*p*p)
    return (PERIOD/(2*count))*math.fsum(
        positive_pair(amplitude*math.sin((k+.5)*math.pi/count)) for k in range(count))


def decide(d):
    return 0 if abs(d) <= .5 else (1 if d > 0 else -1)


def safe(d, budget, correct):
    if correct == 0:
        return abs(d)+budget <= .5
    return correct*d > .5+budget


def alternatives(m, o, d, y0, y, n, h, b, e):
    # Integrate each force separately, dropping whole linear periods only.
    def response(level, age, width):
        w = math.sqrt(2)
        return level*(math.sin(w*age)-math.sin(w*(age-width)))/(w*h)

    half = PERIOD/2
    linear = response(y-d, half+h, h)+response(y, h, h)
    ideal = d
    if m != 1:
        linear += response(y0-o, half+h+e, b)+response(y0, h+e, b)
        turns = 1.5*n*(o*h/250)**2-e/PERIOD
        ideal += (b/h)*o*math.cos(math.tau*turns)
    return ideal, linear


class Solver(M.Replay):
    def __init__(self, rate):
        super().__init__(rate)
        self.direct = 0.

    @lru_cache(maxsize=None)
    def gap(self, state, t):
        assert t > 0
        x, p, _ = M.advance(*state, t, self.rate)
        self.check(M.free(*state)-M.free(x, p))
        return x, p

    @lru_cache(maxsize=None)
    def meet_pair(self, state, first, second, duration):
        start = self.meet(*state, duration, first, 0, False)[:2]
        carry = self.gap(start, PERIOD/2-duration)
        return self.meet(*carry, duration, second, 0, False)[:2]

    @lru_cache(maxsize=None)
    def prepare(self, m, j, old, o):
        n, h, b, e = schedule(m, j)
        after = self.meet_pair((1., 0.), old/100-o, old/100, b)
        excess = period_difference(*after, 4*self.rate)
        duration = PERIOD/2-b+e-(n-1)*excess
        start = self.gap(after, duration)
        if m == 1:
            start = (1., 0.)
        return n, excess, duration, after, start

    def trial(self, key):
        m, j, old, y, o, d = key
        n, excess, gap, after, start = self.prepare(m, j, old, o)
        _, h, b, e = schedule(m, j)

        def read(state):
            _, p = self.meet_pair(state, y/100-d, y/100, h)
            return -p/(.02*h)

        score = read(start)
        if m == 2:
            full = read(self.gap(after, 2.5*PERIOD-b))
            self.direct = max(self.direct, abs(score-full))
            assert decisions(d, d, score) == decisions(d, d, full)
        return (n, excess, gap, *alternatives(m, o, d, old/100, y/100, n, h, b, e), score)


def decisions(limit, linear, score):
    label = decide(score)
    return (decide(limit), decide(linear), label, safe(score, .02, label),
            safe(score, .11, label))


def fresh(law):
    for s in (-1, 0, 1):
        for q in range(-2, 3):
            yield s-q, s, ((6, 16, 1), (24, 4, 4))[law][abs(q)]


def weighted(results, prior, current):
    counts = [0]*7
    past = Counter()
    for o, _, mass in fresh(prior):
        past[o] += mass
    for (o, prior_mass), (d, s, mass) in product(past.items(), fresh(current)):
        for choice, number in results[o, d].items():
            limit, linear, label, ok2, ok11 = choice
            flags = (True, decide(d) == s, limit == s, linear == s, label == s,
                     label == s and ok2, label == s and ok11)
            for i, flag in enumerate(flags):
                counts[i] += flag*number*prior_mass*mass
    return tuple(counts)


def verify(details):
    solvers = Solver(8), Solver(16)
    settings = [(m, j) for m in range(9) for j in ((1, 4, 16) if m == 0 else [4])]
    results = {k: {(o, d): Counter() for o in range(-3, 4) for d in range(-3, 4)}
               for k in settings}
    refinement = cross = 0.
    closest = (math.inf,)
    tally = 0
    with (ROOT/"tests.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "m j oldY Y o d N excess gap limit linear D answer".split()
        keys = product(settings, (563, 763, 963), (583, 783, 983), range(-3, 4), range(-3, 4))
        for ((m, j), old, y, o, d), row in zip(keys, table, strict=True):
            key = m, j, old, y, o, d
            raw = tuple(map(int, row))
            assert len(raw) == 13 and raw[:6] == key
            stored = raw[6], raw[7]/10**15, *(v/S for v in raw[8:12])
            a, b = (solver.trial(key) for solver in solvers)
            for lo, hi, expected in zip(a, b, stored, strict=True):
                refinement = max(refinement, abs(lo-hi))
                cross = max(cross, abs(hi-expected))
            answers = decisions(*stored[-3:])
            assert decisions(*a[-3:]) == decisions(*b[-3:]) == answers
            assert answers[2] == raw[-1]
            results[m, j][o, d][answers] += 1
            closest = min(closest, (abs(abs(b[-1])-.5), key))
            tally += 1
    with (ROOT/"controls.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "m j prior current total blind limit linear wave safe02 safe11".split()
        for (key, old, new), row in zip(product(settings, [0, 1], [0, 1]), table, strict=True):
            counts = weighted(results[key], old, new)
            assert tuple(map(int, row)) == (*key, old, new, *counts)
    if details:
        print("refinement cross closest", refinement, cross, closest)
    for solver in solvers:
        if details:
            print("rate energy angular direct", solver.rate, solver.energy, solver.angular, solver.direct)
        assert max(solver.energy, solver.angular) < 1e-8 and solver.direct < 1e-7
    assert max(refinement, cross) < 1e-7 and tally == 4851
    print("652 verified", tally, "trajectories and 44 weighted comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
