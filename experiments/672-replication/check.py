"""Independent evidence updates and decision regions with exact ticket counts."""

import argparse
import csv
import math
import random
from bisect import bisect
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCENARIOS = ((1, 1, 80), (1, 2, 60), (64, 1, 80))
NOISE = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
CODES = (0, 1, 2, 3)
SETTINGS = ((0, 4, 4), (20, 4, 4), (0, 2, 2),
            (16, 2, 2), (0, 3, 2), (16, 3, 1))
STEPS = 2**14


def classify(d, code):
    # Two mask bits stand for the high action at -1 and at zero.
    if d == -1:
        return 0 if code & 1 else -1
    if d == 0:
        return 1 if code & 2 else 0
    return 1 if d > 0 else -1


def tickets(weights):
    labels = [(s, s-q, count) for q, count in enumerate(weights, -2) for s in (-1, 0, 1)]
    exact = [sum(w for s, d, w in labels if classify(d, mask) == s) for mask in CODES]
    bounds, disagreement = {}, {}
    for lo, hi in product(CODES, repeat=2):
        lower = upper = diff = 0
        for s, d, w in labels:
            left = classify(d, lo)
            right = classify(d, hi)
            diff += w*(left != right)
            lower += w*(left == right == s)
            upper += w*(left == s or right == s)
        bounds[lo, hi] = lower, upper
        disagreement[lo, hi] = diff
    real = {(d, s): tuple(int(classify(d, mask) == s) for mask in CODES)
            for s, d, _ in labels}
    return exact, bounds, disagreement, real


TICKETS = tuple(tickets(w) for w in NOISE)


def read(name, source):
    local = ROOT/name
    with (local if local.is_file() else ROOT.parent/source/"tests.csv").open(newline="") as file:
        return {(int(row["y"]), int(row["d"])): row for row in csv.DictReader(file) if row["j"] == "1"}


def instruments():
    wave = read("pointer_table.csv", "654-pointer")
    interval = read("enclosure_table.csv", "659-enclosure")
    angle = 2**.5/64
    response = math.sin(angle)/angle
    probes = []
    for level in range(8):
        signal, drive = {}, {}
        for d in range(-3, 4):
            key = 431+100*level, d
            for field in ("D", "W"):
                value = int(wave[key][field])
                a, b = (int(interval[key][field+tail])*10**5 for tail in ("lo", "hi"))
                assert a <= value <= b and b-value <= 150000 and value-a <= 150000
            signal[d] = (int(wave[key]["D"])/1e12, d*response)
            writes = (int(wave[key]["W"])/1e12, d*response)
            drive[d] = tuple((1-2*(d % 2))*math.cos(math.pi*(w-d)) for w in writes)
        lookup = {}
        for sensor, index in product((0, 1), (1, 2, 3, 4)):
            left = index/32-2*(signal[-1][sensor]+1)
            right = index/32-2*signal[0][sensor]
            # Both cuts shift by precisely the extra memory needed for a high action.
            lookup[sensor, index] = (tuple(sorted((left, right))), (0, 1 if left < right else 2, 3))
        probes.append((drive, lookup))
    return probes


def bounded(rng, size):
    n = size.bit_length()
    x = rng.getrandbits(n)
    while x >= size:
        x = rng.getrandbits(n)
    return x


def draw(seed):
    rng = random.Random(seed)
    ends = [tuple(sum(row[:i]) for i in range(1, 5)) for row in NOISE]
    for _ in range(STEPS):
        rate, law, level, label, pos = (bounded(rng, n) for n in (8192, 4000, 8, 3, 40))
        d = [label+1-bisect(values, pos) for values in ends]
        yield rate, law, level, label-1, d


class Pointer:
    def __init__(self):
        self.v = .026
        self.u = 0.
        self.values = {0: 0., 16: 0., 20: 0.}

    def update(self, x):
        z = max(-1., min(1., (self.v-.027)/.008))
        gain = .0265625-.01171875*z*(3-z*z)
        for k in self.values:
            self.values[k] += (x-self.values[k])*(k/640 if k else gain)
        self.u += (x-self.u)/100
        self.v += (self.u*self.u-self.v)/2000


class Probability:
    # Probability of slow and signed law contrasts for each rate.
    def __init__(self, scenario):
        j, s, f = scenario
        self.mix = j/8192
        self.first, self.second = 1-s/2000, 1-f/2000
        self.p, self.s, self.f = .5, 0., 0.

    def update(self, d):
        e = .2 if d % 2 == 0 else -.2
        scale = 1+e*(self.s+self.f)
        p = (self.p+e*self.s)/scale
        a = (self.s+e*self.p)/scale
        b = (self.f+e*(1-self.p))/scale
        self.p = p+self.mix*(1-2*p)
        self.s = self.first*(a+self.mix*(b-a))
        self.f = self.second*(b+self.mix*(a-b))


def replay(seed, arm, probes):
    scenario = SCENARIOS[arm-1]
    draws = list(draw(seed))
    rows = [[0]*4 for _ in range(14)]
    gaps = [0]*6
    near = 0
    for source, fast in product((0, 1), repeat=2):
        reader, linear = Pointer(), Pointer()
        filters = Probability(scenario), Probability(SCENARIOS[0])
        for t, (event, switch, level, s, ds) in enumerate(draws):
            if t > 0:
                if event < scenario[0]:
                    fast = 1-fast
                if switch < scenario[1+fast]:
                    source = 1-source
            drives, cuts = probes[level]
            d = ds[source]
            scores, bounds, disagree, actual = TICKETS[source]
            hits = actual[d, s]
            cue = reader.v > .026
            alt = linear.v > .026
            fragile = t != 0 and .026-3.1e-9 <= reader.v <= .026+3.1e-9
            near += int(fragile)
            for i, (k, low, high) in enumerate(SETTINGS):
                m = reader.values[k]
                levels, flags = cuts[0, high if cue else low]
                code = flags[bisect(levels, m)]
                exact = rows[i]
                exact[0] += hits[code]
                exact[1] += scores[code]
                low_levels, low_flags = cuts[0, low] if fragile else (levels, flags)
                high_levels, high_flags = cuts[0, high] if fragile else (levels, flags)
                lower = low_flags[bisect(low_levels, m-1e-5)]
                upper = high_flags[bisect(high_levels, m+1e-5)]
                guaranteed, possible = bounds[lower, upper]
                exact[2] += guaranteed
                exact[3] += possible
                levels, flags = cuts[1, high if alt else low]
                other = flags[bisect(levels, linear.values[k])]
                rows[i+6][0] += hits[other]
                rows[i+6][1] += scores[other]
                gaps[i] += disagree[code, other]
            for i, prior in enumerate(filters, 12):
                action = 3 if prior.s+prior.f > 1/3 else 0
                rows[i][0] += hits[action]
                rows[i][1] += scores[action]
                prior.update(d)
            wave, rect = drives[d]
            reader.update(wave)
            linear.update(rect)
    for row in rows[6:]:
        row[2] = row[3] = row[1]
    if arm == 1:
        assert rows[12] == rows[13]
    return rows, gaps, near


def verify(tests, controls, details):
    probes = instruments()
    assert next(tests) == "arm seed sensor rule cases hits expected lower upper".split()
    assert next(controls) == "arm seed rule differ near".split()
    for arm in range(1, 4):
        totals = [0]*14
        near = 0
        for seed in range(672201, 672249):
            rows, gaps, close = replay(seed, arm, probes)
            near += close
            for index, row in enumerate(rows):
                expected = [arm, seed, index//6, index % 6, 4*STEPS, *row]
                recorded = list(map(int, next(tests)))
                assert expected == recorded, (expected, recorded)
                totals[index] += row[1]
            for rule, gap in enumerate(gaps):
                expected = [arm, seed, rule, gap, close]
                recorded = list(map(int, next(controls)))
                assert expected == recorded, (expected, recorded)
        if details:
            print("arm", arm, "weighted hits", totals, "near", near, flush=True)
    assert next(tests, None) is None and next(controls, None) is None
    print("672 verified 2016 paired scores and 864 disagreement rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    with ((ROOT/"tests.csv").open(newline="") as t, (ROOT/"controls.csv").open(newline="") as c):
        verify(csv.reader(t), csv.reader(c), parser.parse_args().details)
