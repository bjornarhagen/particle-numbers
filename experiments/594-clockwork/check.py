"""Independent delay sweep and rational checks of clock and pointer bounds."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name, header, length, default=None):
    path = ROOT/name
    if default and not path.exists():
        path = ROOT.parent/default
    with path.open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        rows = [tuple(map(int, r)) for r in data]
    assert len(rows) == length and all(len(r) == len(header.split()) for r in rows)
    return rows


def estimates(details):
    h, radius, drift = Q(1, 65536), Q(1, 10**12), Q(1, 10**8)
    length, mass = Q("2.2")*h, Q("1.09")
    assert Q(15, 16)-drift > Q(".93") and Q(17, 16)+drift < Q("1.07")
    assert 2*Q("1.01")*h/Q(".93") < length and Q("1.01")/Q(".93") < mass
    assert Q(".193")+2*drift < Q(".2")
    potential = Q("2.01")*Q(".07")*Q(".4")*length**2
    assert potential < Q(".3")*h*h
    assert 4*potential+Q(".001")*h*h < Q(".93")*drift
    assert 2*Q("2.01")*Q(".07")*Q(".64") < Q(".181")
    assert 9*2*Q(".181")*length**3 < radius
    assert Q(".11")+radius < Q(".12")
    assert 10*Q(".07")*(Q(".12")**2+Q("2.01")*Q("1.00001")/2) < Q(".72")
    assert Q(".077")+Q(".72")*length**2 < Q(".08")
    force = (Q(".72")*length**3/3+Q(".24")*radius*length)/h
    deviation = Q(".154")*length*mass+force
    assert deviation < Q(".37")*h
    projected = Q(".038")*length**2*mass+Q(".077")*force
    assert projected < Q(".40")*h**2
    potential_cost = (Q("2.01")*Q(".08")*length**2)**2/(8*h*h)
    remainder = 2*mass*projected+deviation**2+potential_cost
    assert remainder < Q("1.1")*h**2
    pulse = mass**2*length*Q(".00005")
    area = 2*mass*Q("1.01")*drift*Q(".00022")/Q(".93")**2
    assert remainder+pulse+area < Q(2500, 10**12)
    assert mass**2*Q(".00022")+remainder+pulse < Q(".001")
    assert (Q(".9")/Q("1.07"))**2*Q(".00013")-Q(2500, 10**12) > Q(".00009")
    assert 2*Q("2.01")*Q(".07")*Q(".4")*length**3 < 2*h*h*Q(".00002")
    if details:
        print("potential, backreaction, force integral, projection, remainder, pulse, area",
              [float(x) for x in (potential, 18*Q(".181")*length**3,
                                  force, projected, remainder, pulse, area)])


def sources():
    common = "tick plus_low plus_high minus_low minus_high"
    a = read("limits585.csv", common+" Xgap Egap", 233, "585-reversal/controls.csv")
    b = read("tests589.csv", common, 40, "589-slope/tests.csv")
    assert a[40][0] == 960 and all(t == i for i, (t, *_) in enumerate(b, 960))
    starts = list(a[40][1:5])
    for row in b:
        for j, v in enumerate(row[1:]):
            assert abs(v) < 50000000
            starts[j] += Q(v, 64)
            assert 130000000 <= starts[j] <= 220000000
    return b


def windows(slopes, k, phase, rate):
    # Sweep duration first. Changes of the admissible vertex set occur
    # when a moving end crosses an integer at a fixed start breakpoint.
    fast = 1+Q(rate, 64)+Q(1, 10**8)
    slow = 2-fast
    left, right = (k-920-phase)/fast+920, (k-919+phase)/slow+920
    x, y = 8/fast, 8/slow
    assert 960 <= left and right+y+Q(64*22, 65536*10) <= 1000
    assert right+y-920 < 128
    fixed = {left, right, *range(ceil(left), floor(right)+1)}
    durations = {x, y}
    for t in fixed:
        durations.update(i-t for i in range(ceil(t+x), floor(t+y)+1))
    values = []
    for d in durations:
        edges = {i-d for i in range(ceil(left+d), floor(right+d)+1)}
        for t in edges | fixed:
            cost = [0]*4
            for i in range(floor(t), ceil(t+d)):
                time = Q(min(t+d, i+1)-max(t, i), 64)
                assert time >= 0
                for j, val in enumerate(slopes[i-960][1:]):
                    cost[j] += time*val
            values.append(cost)
    return [op(col) for op, col in zip((min, max, min, max), zip(*values), strict=True)]


def prices(pre, rate, err, late):
    # Corner expansion of the multilinear correction, in millionths.
    terms = []
    scale = (Q(64, 64-rate)**2, Q(64, 64+rate)**2)
    low, high = 130000000, 220000000
    for e, l, xa, xb in product((-err, err), (-err, err), (low, high), (low, high)):
        terms.append(xb*(Q(late+l, 10**6)**2-1)-xa*(Q(10**6+e, 10**6)**2-1))
    bounds = []
    for i in (0, 2):
        candidates = [(p+v)*s for p, v, s in product(pre[i:i+2], terms, scale)]
        bounds += [floor(min(candidates))-5000, ceil(max(candidates))+5000]
    return bounds


def result(group):
    a, b, c, d = zip(*group, strict=True)
    margin = min(-max(b), min(c))
    raw = Q(margin, 10**12*2**31)
    kick = (24*10**18*raw-Q(100, 10**18))/107
    return min(a), max(b), min(c), max(d), max(0, floor(10**6*kick))


def verify(details):
    estimates(details)
    slopes = sources()
    tail = " plus_low plus_high minus_low minus_high shift"
    tests = read("tests.csv", "tick"+tail, 20)
    controls = read("controls.csv", "phase64 speed64 error_ppm late_ppm"+tail, 33)
    cache, rows = {}, []
    cases = [(*r, 10**6) for r in product((0, 1), (0, 1, 2, 4), (0, 100, 1000, 10000))]
    for phase, rate, ppm, late in sorted(cases+[(1, 2, 0, 900000)]):
        key = phase, rate
        if key not in cache:
            cache[key] = [windows(slopes, t, phase, rate) for t in range(965, 985)]
        bands = [prices(item, rate, ppm, late) for item in cache[key]]
        summary = result(bands)
        rows.append((phase, rate, ppm, late, *summary))
        if key == (1, 2) and ppm == 0:
            if late == 10**6:
                assert tests == [(t, *result([band])) for t, band in enumerate(bands, 965)]
                print("primary success including position ±1", summary[-1] >= 2000000)
            else:
                print("both decrease", max(summary[1], summary[3]) < 0)
        if details and key == (1, 2):
            print(rows[-1])
    assert controls == rows
    print("inconclusive or wrong with width errors", sum(r[2] > 0 and r[-1] == 0 for r in rows))
    print("594 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
