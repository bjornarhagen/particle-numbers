"""Reciprocal read and write kicks with damped pointer propagation."""

import csv
import importlib.util
import math
import random
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", FILE)
SOURCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOURCE)
OMEGA = math.sqrt(2)
P = 2*math.pi/OMEGA
A = .95
LOSS = -math.log(A)/P
KICK = OMEGA*(1-A)*math.exp(3*LOSS*P/4)
WEIGHTS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
UNIT = 10**12
SHIFTS = range(-3, 4)


def emissions(rate):
    solver = SOURCE.Simulation(rate)
    rows = {}
    for j, y, d in product((1, 8), range(431, 1132, 100), SHIFTS):
        h = j/64
        c, p, first, _ = solver.contact(1., 0., (y-d*100)/10000, h, .13)
        before = SOURCE.energy(c, p)
        c, p = SOURCE.observer(c, p, P/2-h, rate)
        solver.balance(SOURCE.energy(c, p)-before)
        c, p, last, _ = solver.contact(c, p, y/10000, h, .73)
        free = SOURCE.energy(c, p)
        target, speed = SOURCE.observer(c, p, P/4, rate)
        solver.balance(SOURCE.energy(target, speed)-free)
        D = -p/(.02*h)
        W = (1-target)/(.01*OMEGA*h)
        ledger = tuple(a+b for a, b in zip(first, last))
        solver.balance(sum(ledger[:3])-ledger[3]-free)
        rows[j, y, d] = D, W, free, *ledger, c, p
    print("632 rate balance", rate, solver.worst)
    assert solver.worst < 1e-8
    return rows


def energy(state):
    m, v = state
    return (v*v+(2+LOSS**2)*m*m)/2


def travel(state, quarters):
    m, v = state
    # Exact quarter rotations in the damped coordinates.
    sign = 1 if quarters == 1 else -1
    scale = math.exp(-LOSS*P*quarters/4)*sign
    after = scale*(v+LOSS*m)/OMEGA
    return after, -scale*OMEGA*m-LOSS*after


def read(m, c, p, h):
    return p-.02*h*(7/16+m/2), -.01*h*(c-1)


def label(d):
    if abs(d) == .5:
        return 9
    return int(d > .5)-int(d < -.5)


@lru_cache(None)
def labels(regime, d):
    return {s: WEIGHTS[regime][s-d+2] for s in (-1, 0, 1) if abs(s-d) <= 2}


class Device:
    def __init__(self):
        self.pointer = self.signed = (0., 0.)
        self.arithmetic = self.write = self.heat = self.peak = 0.
        self.counts = [0]*14
        self.distance = 1.

    def test(self, other, regime, y, actual, truth, j, launches):
        # Evaluate the same read on every possible fresh pair before writing.
        h = j/64
        m, v = self.pointer
        count = self.counts
        count[12+regime] += m > .125
        for d in SHIFTS:
            masses = labels(regime, d)
            D, _, _, _, _, _, _, c, p = launches[j, y, d]
            blocked, crossed, signed, known, shifted = (
                -read(value, c, p, h)[0]/(.02*h) for value in
                (0., other.pointer[0], self.signed[0], .2-.4*regime, m))
            estimate = d+7/16+self.arithmetic/2
            safe = label(shifted) if abs(abs(shifted)-.5) > .01 else 9
            votes = (label(d), max(masses, key=masses.get), label(D), label(blocked),
                     label(crossed), label(signed), label(known), label(estimate),
                     label(shifted), safe)
            for k, vote in enumerate(votes):
                count[k] += masses.get(vote, 0)
            count[10] += (votes[7] != votes[8])*sum(masses.values())
            self.distance = min(self.distance, abs(abs(shifted)-.5))
            if d == actual:
                count[11] += votes[8] == truth

    def advance(self, h, d, pair):
        _, W, _, _, _, _, _, c, p = pair
        m, v = self.pointer
        shifted, dv = read(m, c, p, h)
        cost = (shifted**2-p**2+(v+dv)**2-v**2)/2
        self.peak = max(self.peak, abs(cost))
        # Zero elapsed time. Undo the exact impulse on both coordinates.
        assert abs((shifted-(shifted-p))-p) < 1e-14
        at_write = travel((m, (v+dv)-dv), 1)
        x, speed = at_write
        recoil = -KICK*x*math.pi*math.sin(math.pi*W)/(.01*OMEGA*h)
        assert abs(recoil) < 1e-10
        after = x, speed-KICK*math.cos(math.pi*W)
        self.pointer = travel(after, 3)
        self.write += energy(after)-energy(at_write)
        self.heat += energy((m, v))-energy(at_write)+energy(after)-energy(self.pointer)
        expected = A*m+(1-A)*math.cos(math.pi*W)
        assert abs(self.pointer[0]-expected) < 1e-12
        assert abs(self.pointer[1]+LOSS*expected) < 1e-12
        x, speed = travel(self.signed, 1)
        self.signed = travel((x, speed-KICK*W/3), 3)
        self.arithmetic = A*self.arithmetic+(1-A)*(-1 if d % 2 else 1)

    def result(self):
        final = energy(self.pointer)
        assert self.heat >= 0 and abs(self.write-self.heat-final) < 1e-8
        return (*self.counts, self.write, self.heat, final, self.peak)


def draw(regime, quantile):
    for q, weight in enumerate(WEIGHTS[regime], -2):
        if quantile < weight:
            return q
        quantile -= weight
    raise AssertionError


def experiment(launches):
    worst = (1.,)
    rows = {}
    for j, hazard, seed in product((1, 8), (0, 2, 10, 50), range(653101, 653117)):
        rng = random.Random(seed)
        devices = (Device(), Device())
        phase = 0
        for i in range(512):
            if rng.randrange(100) < hazard and i:
                phase = 1-phase
            y, truth = 431+100*rng.randrange(8), rng.randrange(3)-1
            quantile = rng.randrange(40)
            laws = phase, 1-phase
            actual = [truth-draw(law, quantile) for law in laws]
            for side, machine in enumerate(devices):
                machine.test(devices[1-side], laws[side], y, actual[side], truth, j, launches)
            for machine, d in zip(devices, actual):
                machine.advance(j/64, d, launches[j, y, d])
        for side, machine in enumerate(devices):
            key = (j, hazard, seed, side)
            rows[key] = machine.result()
            worst = min(worst, (machine.distance, key))
    print("Closest pointer decision", worst)
    return rows


def save(name, header, coarse, fine, flags):
    rows = []
    largest = (0.,)
    for key, values in fine.items():
        assert coarse[key][:flags] == values[:flags], (key, coarse[key], values)
        deviation = max(abs(x-y) for x, y in zip(values[flags:], coarse[key][flags:]))
        largest = max(largest, (deviation, key))
        recorded = values[flags:] if flags else values[:7]
        rows.append((*key, *values[:flags], *(round(x*UNIT) for x in recorded)))
    print(name, len(rows), "max refinement", largest)
    assert largest[0] < (1e-6 if flags else 1e-7)
    with (ROOT/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    lo, hi = emissions(256), emissions(512)
    save("tests", "j y d D W release launch on off outgoing", lo, hi, 0)
    save("controls", "j hazard seed start base oracle direct blocked crossed linear "
         "known arithmetic pointer safe differ hits routeA routeB write heat final peak",
         experiment(lo), experiment(hi), 14)
