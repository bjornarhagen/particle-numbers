"""Exact interval arithmetic for two smooth contacts on one mechanical clock."""

import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
U, PPM = 10**12, 10**6
H = Q(1, 65536)
SIGMA = Q(1, 10**18)
DRIFT = Q(1, 10**8)
MIN_X, MAX_X = 130000000, 220000000
PAD = 2500
TAIL = " plus_low plus_high minus_low minus_high shift"


def load(alias, original, header, n):
    path = ROOT/alias
    if not path.exists():
        path = ROOT.parent/original
    with path.open(newline="") as stream:
        raw = csv.reader(stream)
        assert next(raw) == header.split()
        rows = [tuple(map(int, row)) for row in raw]
    assert len(rows) == n and all(len(row) == len(header.split()) for row in rows)
    return rows


def setup():
    fields = "tick plus_low plus_high minus_low minus_high"
    derivatives = load("tests589.csv", "589-slope/tests.csv", fields, 40)
    reference = load("limits585.csv", "585-reversal/controls.csv", fields+" Xgap Egap", 233)
    anchor = reference[40]
    assert anchor[0] == 960 and min(anchor[1:5])-31250000 > MIN_X
    assert max(anchor[1:5])+31250000 < MAX_X
    sums = [(0,)*4]
    for t, (k, *row) in enumerate(derivatives, 960):
        assert k == t and row[0] < row[1] and row[2] < row[3]
        assert max(map(abs, row)) < 50000000
        sums.append(tuple(a+b for a, b in zip(row, sums[-1], strict=True)))

    def primitive(t):
        assert 960 <= t <= 1000
        i = min(39, floor(t)-960)
        z = t-960-i
        return tuple(a+z*b for a, b in zip(sums[i], derivatives[i][1:], strict=True))
    return primitive


def integers(a, b):
    return range(ceil(a), floor(b)+1)


def extrema(primitive, k, phase, error):
    # Consider first-start and elapsed ticks. Breaks occur at integer start
    # or integer end, independently of the shape of the intervening slopes.
    low, high = 1-error-DRIFT, 1+error+DRIFT
    a, b = 920+(k-920-phase)/high, 920+(k+1-920+phase)/low
    c, d = 8/high, 8/low
    starts = {a, b, *integers(a, b)}
    for gap in (c, d):
        starts.update(i-gap for i in integers(a+gap, b+gap))
    changes = []
    for t in starts:
        left = primitive(t)
        for end in (t+c, t+d, *integers(t+c, t+d)):
            right = primitive(end)
            changes.append(tuple(Q(v-u, 64) for u, v in zip(left, right, strict=True)))
    return tuple(op(row) for op, row in zip((min, max)*2, zip(*changes), strict=True))


def product(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def actual(bounds, speed, width, late):
    # The common nominal rate multiplies the entire energy difference.
    factor = (1/(1+speed)**2, 1/(1-speed)**2)
    early = product((1-(1+width)**2, 1-(1-width)**2), (MIN_X, MAX_X))
    later = product(((late-width)**2-1, (late+width)**2-1), (MIN_X, MAX_X))
    out = []
    for i in (0, 2):
        pair = tuple(bounds[i+j]+early[j]+later[j] for j in (0, 1))
        a, b = product(pair, factor)
        out.extend((floor(a-2*PAD), ceil(b+2*PAD)))
    return out


def summary(rows):
    result = tuple(op(values) for op, values in zip((min, max)*2, zip(*rows), strict=True))
    distance = max(0, min(-result[1], result[2]))
    velocity = Q(6, 25)*2*H**2*distance/(U*SIGMA)-SIGMA
    return (*result, max(0, floor(velocity*PPM*100/107)))


def tables():
    primitive = setup()
    tests, controls = [], []
    for phase in (0, 1):
        for speed in (0, 1, 2, 4):
            rate_error = Q(speed, 64)
            all_bounds = [extrema(primitive, t, phase, rate_error) for t in range(965, 985)]
            widths = [(j, PPM) for j in (0, 100, 1000, 10000)]
            if (phase, speed) == (1, 2):
                widths.insert(0, (0, 900000))
            for width, late in widths:
                rows = [actual(b, rate_error, Q(width, PPM), Q(late, PPM)) for b in all_bounds]
                if (phase, speed, width, late) == (1, 2, 0, PPM):
                    tests = [(t, *summary([row])) for t, row in enumerate(rows, 965)]
                controls.append((phase, speed, width, late, *summary(rows)))
    return tests, controls


def write(name, header, data):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow((header+TAIL).split())
        out.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    rows, checks = tables()
    write("tests.csv", "tick", rows)
    write("controls.csv", "phase64 speed64 error_ppm late_ppm", checks)
    print("primary and controls", [row for row in checks if row[:2] == (1, 2)])
