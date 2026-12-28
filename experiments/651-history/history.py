"""Carry two unlabeled input differences through four 632 contacts."""

import csv
import importlib.util
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import cos, floor, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", FILE)
PHYSICS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PHYSICS)
LEVELS = (543, 643, 743, 843)
SETTINGS = ((0, 1), (0, 4), (0, 8), (1, 1), (2, 1), (3, 1), (4, 1))
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
UNIT = 10**12
OMEGA = sqrt(2)
T = pi/OMEGA


def round_clip(value):
    return min(3, max(-3, floor(value+.5)))


def policy(d, use_a=False):
    if use_a and abs(d) <= 1:
        return -int(d == 0)
    return (d > 0)-(d < 0)


def read(value):
    d = round_clip(value)
    previous = round_clip(8*(value-d))
    return previous, d, policy(d), policy(d, previous % 2 == 0), policy(d, abs(previous) == 2)


def interval(value, error):
    def index(x):
        o, d = read(x)[:2]
        return 7*d+o
    lo, hi = index(value-error), index(value+error)
    votes = {policy((k+3)//7, abs((k+3) % 7-3) == 2) for k in range(lo, hi+1)}
    return (votes.pop() if len(votes) == 1 else 9), lo, hi


def scores(wave, linear):
    safe, first, last = interval(wave, .02)
    return (*read(wave), read(linear)[-1], safe, interval(wave, .07)[0], first, last)


def oscillator(inputs, widths, starts, skip):
    end = starts[-1]+widths[-1]
    total = 0.
    for i, (level, width, when) in enumerate(zip(inputs, widths, starts)):
        if skip and i < 2:
            continue
        half = OMEGA*width/2
        total += level*width*(sin(half)/half)*cos(OMEGA*(end-when)-half)
    return total/(100*widths[-1])


class Machine:
    def __init__(self, rate):
        self.sim = PHYSICS.Simulation(rate)
        self.max_reset = 0.

    @lru_cache(None)
    def push(self, position, velocity, level, width, free, enabled):
        c, p, cost, _ = self.sim.contact(position, velocity, level/10000, width, .32, g=enabled)
        if free:
            energy = PHYSICS.energy(c, p)
            c, p = PHYSICS.observer(c, p, free, self.sim.rate)
            self.sim.balance(PHYSICS.energy(c, p)-energy)
        return c, p, sum(cost[:3])-cost[3]

    def observe(self, inputs, mode, h):
        widths = (h/8, h/8, h, h)
        shift = {3: -.1, 4: .1}.get(mode, 0.)
        starts = 0., T, 2*T, 3*T+shift
        c, p, net = 1., 0., 0.
        for i, (level, width) in enumerate(zip(inputs, widths)):
            if mode == 1 and i == 2:
                removed = PHYSICS.energy(c, p)
                self.max_reset = max(self.max_reset, removed)
                net -= removed
                c, p = 1., 0.
            free = starts[i+1]-starts[i]-width if i < 3 else 0.
            enabled = int(mode != 2 or i >= 2)
            c, p, gain = self.push(c, p, level, width, free, enabled)
            net += gain
        self.sim.balance(net-PHYSICS.energy(c, p))
        return oscillator(inputs, widths, starts, mode in (1, 2)), -p/(.02*h)


def tables():
    distributions = []
    for weights in LAWS:
        by_difference = defaultdict(Counter)
        for s in range(-1, 2):
            for q, weight in zip(range(-2, 3), weights):
                by_difference[s-q][s] += weight
        distributions.append(by_difference)
    return distributions


def exact(distributions):
    buckets = [defaultdict(Counter) for _ in range(6)]
    for law, table in enumerate(distributions):
        for past, y, o, d in product(LEVELS, LEVELS, table, table):
            x, previous = y-100*d, past-100*o
            keys = x, y, (x, y), (x, y, law), (x, y, o % 2), (previous, past, x, y)
            for s, weight in table[d].items():
                mass = weight*sum(table[o].values())
                for lookup, key in zip(buckets, keys):
                    lookup[key][s] += mass
    return [sum(max(labels.values()) for labels in by_key.values()) for by_key in buckets]


def generate(low, high, laws):
    rows = []
    counts = []
    error = (0.,)
    for mode, j in SETTINGS:
        blocks = {ab: [0]*11 for ab in product((0, 1), repeat=2)}
        radius = lin_radius = 0.
        for old_y, y, prior, actual in product(LEVELS, LEVELS, range(-3, 4), range(-3, 4)):
            key = (mode, j, old_y, y, prior, actual)
            levels = (old_y-100*prior, old_y, y-100*actual, y)
            args = levels, mode, j/32
            a, b = low.observe(*args)
            linear, wave = high.observe(*args)
            error = max(error, (abs(wave-b), key), (abs(linear-a), key))
            nums = round(linear*UNIT), round(wave*UNIT)
            flags = scores(wave, linear)
            assert flags == scores(b, a) == scores(nums[1]/UNIT, nums[0]/UNIT), (key, flags)
            rows.append((*key, *nums, *flags[:5]))
            _, _, blind, parity, history, simulated, small, large, left, right = flags
            target = actual+prior/8
            radius = max(radius, abs(wave-target))
            lin_radius = max(lin_radius, abs(linear-target))
            correct = left == right == 7*actual+prior
            for (past, now), counts_by_reader in blocks.items():
                scale = sum(laws[past][prior].values())
                labels = laws[now][actual]
                total = sum(labels.values())
                readers = (policy(actual), policy(actual, now == 0), read(target)[-1],
                           simulated, blind, parity, history, small, large)
                values = [total, *(labels[v] for v in readers), total*correct]
                for i, weight in enumerate(values):
                    counts_by_reader[i] += scale*weight
        for (past, now), values in blocks.items():
            assert values[0] == 16*120**2
            counts.append((mode, j, past, now, *values))
        print("mode j", mode, j, "max distortion wave linear", radius, lin_radius)
    assert error[0] < 1e-7 and len(rows) == 5488 and len(counts) == 28
    print("Max refinement", error, "balance", low.sim.worst, high.sim.worst,
          "max reset debit", high.max_reset)
    assert max(low.sim.worst, high.sim.worst) < 1e-8
    return rows, counts


def write(name, header, rows):
    with (ROOT/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    laws = tables()
    print("Best X, Y, pair, informed, pair + parity, complete out of 460800", exact(laws))
    trials, totals = generate(Machine(256), Machine(512), laws)
    write("tests", "mode j oldY Y o d linear D old now blind parity history", trials)
    write("controls", "mode j prior current total baseline informed arithmetic linear "
          "blind parity history safe02 safe07 pair02", totals)
