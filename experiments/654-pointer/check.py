"""Replay with 632 intensity dynamics, then a scalar recurrence at release."""

import argparse
import csv
import importlib.util
import math
import random
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
PATH = HERE/"replay632.py"
if not PATH.exists():
    PATH = HERE.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay632", PATH)
MODEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODEL)
T = math.pi*math.sqrt(.5)
LAMBDA = math.log(20/19)/(2*T)
DIFF = range(-3, 4)
LEVELS = range(431, 1132, 100)
LAW = ((6, 16, 1, 0, 0), (24, 4, 4, 0, 0))
BOUND = (1e-7, 1e-6)


def fields(rate):
    audit = MODEL.Replay(rate)
    data = {}
    for j, y, d in product((1, 8), LEVELS, DIFF):
        h = j/64
        c, p, earlier, _ = audit.meet(1., 0., h, y/100-d, 0, True)
        initial = MODEL.free(c, p)
        c, p, _ = MODEL.advance(c, p, T-h, rate)
        audit.check(initial-MODEL.free(c, p))
        c, p, fresh, _ = audit.meet(c, p, h, y/100, 0, False)
        release = MODEL.free(c, p)
        position, speed, _ = MODEL.advance(c, p, T/2, rate)
        audit.check(release-MODEL.free(position, speed))
        ledger = tuple(sum(pair) for pair in zip(earlier, fresh))
        D, W = -50*p/h, 50*math.sqrt(2)*(1-position)/h
        data[j, y, d] = D, W, release, *ledger, c-1
    assert max(audit.energy, audit.angular) < 1e-8
    return data


@lru_cache(None)
def stream(hazard, seed, side):
    # Derive the inverse CDF from the symmetric count of each letter.
    rng = random.Random(seed)
    regime = side
    result = []
    choices = [[i for i in range(-2, 3) for _ in range(law[abs(i)])] for law in LAW]
    for n in range(512):
        flip = rng.randrange(100)
        regime ^= int(n > 0 and flip < hazard)
        y = LEVELS[rng.randrange(len(LEVELS))]
        s = rng.randrange(3)-1
        noise = choices[regime][rng.randrange(40)]
        result.append((regime, y, s, s-noise))
    return result


def decision(x):
    if x < -.5:
        return -1
    if x > .5:
        return 1
    return 0 if -.5 < x < .5 else 9


def weights(law, d):
    return tuple(LAW[law][abs(s-d)] for s in (-1, 0, 1))+(0,)*8


def evaluate(key, data):
    j, hazard, seed, start = key
    obs = stream(hazard, seed, start)
    other = stream(hazard, seed, 1-start)
    delta_h = j/6400
    # m for each of four writes. No pointer solver or gradient calls.
    m = wrong = linear = ideal = 0.
    counts = [0]*14
    write = dissipated = peak = 0.
    for (regime, y, truth, actual), (_, _, _, swapped) in zip(obs, other):
        offsets = [7/16+.5*z for z in (0., wrong, linear, .2 if not regime else -.2, m)]
        counts[12+regime] += int(m > 1/8)
        for d in DIFF:
            D = data[j, y, d][0]
            dist = weights(regime, d)
            counts[0] += dist[1+(d > 0)-(d < 0)]
            counts[1] += max(dist)
            counts[2] += dist[1+decision(D)]
            for i in range(4):
                counts[3+i] += dist[1+decision(D+offsets[i])]
            prediction = decision(d+.4375+ideal/2)
            counts[7] += dist[1+prediction]
            shifted = D+offsets[-1]
            readout = decision(shifted)
            counts[8] += dist[1+readout]
            if decision(shifted-.01) == decision(shifted+.01):
                counts[9] += dist[1+readout]
            counts[10] += sum(dist)*(prediction != readout)
            if d == actual:
                counts[11] += readout == truth
        D, W, *_, x = data[j, y, actual]
        inc = offsets[-1]
        impulse = delta_h*x
        delta_k = (2*delta_h**2*inc*(2*D+inc)+impulse*(LAMBDA*m+impulse/2))
        peak = max(peak, abs(delta_k))
        y_other = data[j, y, swapped][1]
        following = (19*m+math.cos(math.pi*W))/20
        before_quarter = math.sqrt(.95)*m*m
        after_quarter = following**2/.95**1.5
        write += after_quarter-before_quarter
        dissipated += ((1+LAMBDA**2)*m*m-before_quarter
                       +after_quarter-(1+LAMBDA**2)*following**2)
        m = following
        wrong = (19*wrong+math.cos(math.pi*y_other))/20
        linear = (19*linear+W/3)/20
        ideal = (19*ideal+(1 if actual % 2 == 0 else -1))/20
    end = (1+LAMBDA**2)*m*m
    assert abs(write-dissipated-end) < 1e-8
    return *counts, write, dissipated, end, peak


def records(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for row in rows:
            yield tuple(map(int, row))


def verify(details):
    low, high = fields(8), fields(16)
    rows = records("tests", "j y d D W release launch on off outgoing")
    errors = [0.]*4
    distortions = defaultdict(lambda: [0., 0.])
    for key, row in zip(high, rows, strict=True):
        assert len(row) == 10 and row[:3] == key
        j, _, d = key
        a, b = low[key], high[key]
        errors[0] = max(errors[0], *(abs(x-y) for x, y in zip(a, b)))
        errors[1] = max(errors[1], *(abs(x-y*1e-12) for x, y in zip(b, row[3:])))
        for i in range(2):
            distortions[j][i] = max(distortions[j][i], abs(b[i]-d))
    assert max(errors[:2]) < BOUND[0]
    controls = records("controls", "j hazard seed start base oracle direct blocked crossed linear "
                       "known arithmetic pointer safe differ hits routeA routeB write heat final peak")
    keys = product((1, 8), (0, 2, 10, 50), range(653101, 653117), range(2))
    totals = defaultdict(lambda: [0]*14)
    peaks = defaultdict(float)
    work = defaultdict(float)
    for key, row in zip(keys, controls, strict=True):
        assert len(row) == 22 and row[:4] == key
        a, b = evaluate(key, low), evaluate(key, high)
        assert a[:14] == b[:14] == row[4:-4], (row, a, b)
        errors[2] = max(errors[2], *(abs(x-y) for x, y in zip(a[-4:], b[-4:])))
        errors[3] = max(errors[3], *(abs(x-y*1e-12) for x, y in zip(b[-4:], row[-4:])))
        assert max(errors[2:]) < BOUND[1], (row, a, b)
        study = key[:2]
        peaks[study] = max(peaks[study], b[-1])
        work[study] += b[-4]
        for i in range(14):
            totals[study][i] += b[i]
    if details:
        print("Refinement and replay, wave and pointer", errors)
        print("Maximum errors in D,W", dict(distortions))
        print("Pooled counts in CSV order, peak read cost, mean net write cost per step")
        for key, count in totals.items():
            print(key, count, peaks[key], work[key]/16384)
    print("654 verified 112 launch pairs and 256 streams")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
