"""568. Independent replay using scaled detector dynamics and finite differences."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import hypot
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay566.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"566-invariants"/"check.py"
SPEC = spec_from_file_location("replay566", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
UNIT = 32768
STEP = UNIT//1024
PREFIX = "den a signal reference"
SETTINGS = [(n, a, s, 139-s) for n in (30, 54) for a, s in ((-5, 68), (0, 73), (3, 66))]


def bounds():
    # In 566, ||R''|| <= 100 A. Since exp(x) <= 1/(1-x)
    # on this range, a bound of 620 holds for the difference.
    jump = Fraction(9, 2048)
    assert 200*(Fraction(29, 10)+Fraction(1, 10**8))/(1-jump) < 620
    assert Fraction(2, 10**8)+Fraction(620, 8*1024**2) < Fraction(1, 10000)


class Branch(base.Flux):
    def __init__(self, key, sign, grid):
        super().__init__(*grid)
        y, p = self.begin((*key, 1, sign))
        self.initial = self.values(y, p)[0][2]
        self.charge = 0.
        self.run(y, p, 2, 14)
        self.fields = y, p

    def step(self, state, rate):
        self.rate = rate
        self.advance(*state, 2, Fraction(8, rate))

    def measure(self, state):
        self.sample_state(*state, 2)
        data, _ = self.values(*state)
        self.charge = max(self.charge, abs(data[2]/self.initial-1))
        result = data[:2]/abs(data[2])
        assert result[0] < 2.9
        return result

    def refined(self):
        y, p = self.prior
        for i in range(1, STEP):
            self.step((y, p), UNIT)
            yield self.measure((y, p))

    def advance_coarse(self):
        self.prior = tuple(x.copy() for x in self.fields)
        self.step(self.fields, 1024)
        return self.measure(self.fields)


def both(key, grid, verbose):
    branches = [Branch(key, sign, grid) for sign in (1, -1)]
    start = np.array([obj.measure(obj.fields) for obj in branches])
    data = {0: start}
    old = start[0]-start[1]
    for tick in range(STEP, 2*UNIT+1, STEP):
        current = np.array([obj.advance_coarse() for obj in branches])
        new = current[0]-current[1]
        if not np.all(((old > .0001) & (new > .0001)) |
                      ((old < -.0001) & (new < -.0001))):
            interior = zip(*(obj.refined() for obj in branches), strict=True)
            for i, pair in enumerate(interior, 1):
                data[tick-STEP+i] = np.array(pair)
        data[tick] = current
        old = new
    for obj in branches:
        assert max(obj.charge, obj.drift) < 1e-5 and obj.boundary < 1e-7
        if verbose:
            print("FD", grid, key, len(data), "charge, energy, edge",
                  obj.charge, obj.drift, obj.boundary, flush=True)
    return data


def zero(ticks, v):
    # Orient both coordinates in increasing order. Enumerate exact
    # zeros separately, then interpolate across strict sign changes.
    roots = list(ticks[v == 0])
    left, right = v[:-1], v[1:]
    for i in np.flatnonzero(np.sign(left)*np.sign(right) == -1):
        a, b = abs(left[i]), abs(right[i])
        roots.append((ticks[i]*b+ticks[i+1]*a)/(a+b))

    dt = ticks[1:]-ticks[:-1]
    bound = 2e-8+(620/8)*(dt/UNIT)**2
    mask = (np.minimum(left, right) <= bound) & (np.maximum(left, right) >= -bound)
    suspects = np.flatnonzero(mask)
    extent = (-1, -1)
    certified = v[0] < -2e-8 and v[-1] > 2e-8 and len(suspects) > 0
    if len(suspects):
        extent = (ticks[suspects[0]], ticks[suspects[-1]+1])
        certified = certified and np.all((right-left)[mask] > 4e-8+310*(dt[mask]/UNIT)**2)
    return roots, extent, certified


def nearest(d):
    # All vertices plus the orthogonal projection on each open segment.
    best = min((hypot(*v), t/1024) for t, v in enumerate(d))
    for k in range(len(d)-1):
        a, b = d[k]
        c, e = d[k+1]
        first = a*(a-c)+b*(b-e)
        last = c*(c-a)+e*(e-b)
        if min(first, last) > 0:
            offset = first/(first+last)
            hit = abs(a*e-b*c)/hypot(a-c, b-e)
            best = min(best, (hit, (k+offset)/1024))
    return 14+best[1], best[0]


def analyze(records):
    ticks = np.array(sorted(records))
    data = np.array([records[t] for t in ticks])
    diff = data[:, 0]-data[:, 1]
    A, flagsA, stableA = zero(ticks, -diff[:, 0])
    B, flagsB, stableB = zero(ticks, diff[:, 1])
    t, dmin = nearest(diff[ticks % STEP == 0])
    if A and B:
        gap, a, b = min((abs(x-y), x, y) for x in A for y in B)
        values = 14+a/UNIT, 14+b/UNIT, gap/UNIT
    else:
        values = (-1, -1, -1)
    return (len(A), len(B), *values, t, dmin, *flagsA, *flagsB, int(stableA and stableB))


def match(row, truth):
    assert tuple(row[:2]) == truth[:2] and tuple(row[7:]) == truth[7:]
    assert abs(row[6]-truth[6]) < 1e-6
    assert max(abs(a-b) for a, b in zip(row[2:6], truth[2:6])) < 1e-4


def table(file, fields, n):
    with (ROOT/file).open(newline="") as f:
        source = csv.reader(f)
        header = (PREFIX+" "+fields).split()
        assert next(source) == header
        rows = [list(map(int, line)) for line in source]
    assert len(rows) == n and all(len(line) == len(header) for line in rows)
    return iter(rows)


def verify(details):
    bounds()
    fields = "numA numB qA qB gap qmin dmin loA hiA loB hiB simple"
    tests = table("tests.csv", fields, 6)
    controls = table("controls.csv", "tick Aplus Bplus Aminus Bminus", 774)
    for key in SETTINGS:
        low = both(key, (16, 128), details)
        high = both(key, (24, 256), details)
        assert low.keys() == high.keys()
        assert max(np.max(abs(low[t]-high[t])) for t in low) < 1e-6
        answer = analyze(high)
        match(analyze(low), answer)
        row = next(tests)
        assert tuple(row[:4]) == key
        row[6:11] = [x/10**7 if x != -1 else -1 for x in row[6:11]]
        match(row[4:], answer)
        if details:
            print(key, answer, flush=True)
        for j in range(129):
            saved = next(controls)
            assert tuple(saved[:5]) == (*key, 896+j)
            actual = high[j*512].ravel()
            assert np.max(abs(actual-np.array(saved[5:])/10**9)) < 1e-6
    print("568 verified 6 paired tests and 774 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
