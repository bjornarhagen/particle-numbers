"""Audit the three traces using the independent first-order 493 equations."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import accumulate
from math import ceil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def load_equations():
    original = ROOT.parent/"493-witness"/"check.py"
    file = original if original.exists() else ROOT/"replay493.py"
    spec = spec_from_file_location("wave493_lifted", file)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


s = load_equations()
ALL = tuple(range(2*s.L+1))
MEAN = (s.L,)
NONZERO = tuple(j for j in ALL if j != s.L)
ODD = tuple(j for j in ALL if (j-s.L) % 2)
EXTRA = tuple(j for j in NONZERO if j not in ODD)


def observe(state, selected):
    return [[x if j in selected else 0 for j, x in enumerate(row)] for row in state]


def value(vector, selected, error):
    x = sum(vector[j] for j in selected)
    return Q(x-error, s.S), Q(x+error, s.S)


def solve():
    assert 16*s.S*s.S*(s.D+1)*(2*s.L+1) < s.HALF
    assert s.K <= 16 and 4*s.K**2+5+3*(2+s.EPSILON)**2 <= 1100
    assert set(NONZERO) == set(ODD).union(EXTRA) and not set(ODD).intersection(EXTRA)
    events = [[], [], []]
    snapshots = []
    a, v, radius = s.initial()
    largest = 0
    for i in range(18*s.J):
        A, V, mag, defect0, defect1 = s.step(a, v)
        assert mag <= 2
        z = (1+3*(mag+s.EPSILON)**2)/s.J
        assert 0 < z < 1
        radius = ceil((radius+s.S*(defect0+defect1)/s.J)/(1-z))
        assert radius < s.EPSILON*s.S, ("first exit", i, radius)
        # The residual is on the full force in both projected cases.
        for p, indices in enumerate((ALL, NONZERO, ODD)):
            if p or i < 16*s.J:
                event = s.peak(observe(A, indices), observe(V, indices), radius, defect1, i)
                if event:
                    events[p].append(event)
        # On [0,1] a polynomial lies in the convex hull of its
        # partial coefficient sums, including its value at one.
        signed = [sum(row[j] for j in EXTRA) for row in A]
        local = max(map(abs, accumulate(signed)))+radius
        largest = max(largest, local)
        a = list(map(sum, zip(*A)))
        v = list(map(sum, zip(*V)))
        if i+1 in (20, 80, 160, 240, 320, 360):
            groups = ALL, MEAN, NONZERO, ODD, EXTRA
            snapshots.append(((i+1)//s.J, [value(a, group, radius) for group in groups]))
    return events, snapshots, Q(largest, s.S), Q(radius, s.S)


def score(events, snapshots, limit):
    T = s.times(s.frac(10), s.plus(s.arc(2), s.arc(3)))
    M = s.threshold(T, 0)
    assert s.inside(M, ".000388", ".000389")
    tests, controls, misses = [], [], []
    for p, items in enumerate(events):
        count = (9, 10, 10)[p]
        if len(items) != count:
            misses.append(("stationary count", p, len(items)))
        before = Q(0)
        for j, (t, data, maximum) in enumerate(items, 1):
            assert t[0] > before
            before = t[1]
            f = data[0]
            light = s.square_interval(f)
            gap = light[0]-M[1], light[1]-M[0]
            high = int(s.higher(light, M)) if maximum else -1
            tests.append((p, j, s.down(t, 5), s.down(f, 7), s.down(light, 8), s.down(gap, 8), high))
            if f[0]*(-1)**j < 0 or high != int(j < count):
                misses.append(("event", p, j))
            if j < 7:
                if s.higher(light, s.threshold(T, j)) != (j <= 5):
                    misses.append(("early", p, j))
                if j == 6 and not s.inside(light, ".007", ".01"):
                    misses.append(("gate", p, j))
                if j <= 5 and light[0] <= Q(1, 100):
                    misses.append(("gate", p, j))
            ranges = {9: (".00046", ".00055"), 10: (".00017", ".00024")}
            if p and j in ranges and not s.inside(light, *ranges[j]):
                misses.append(("height", p, j))
    for t, fields in snapshots:
        controls.append((t, *(s.down(field, 7) for field in fields)))
        if t == 18 and not s.inside(fields[1], ".05", ".09"):
            misses.append("final mean")
    if limit >= Q(1, 10000) or limit*2*(2+s.EPSILON) >= Q(41, 100000):
        misses.append("uniform difference")
    return tests, controls, misses


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    events, snapshots, bound, error = solve()
    tests, controls, misses = score(events, snapshots, bound)
    observed = table("tests.csv", "p j time field peak margin high", len(tests))
    fixed = table("controls.csv", "time raw mean centered odd extra", 6)
    assert list(observed) == tests and list(fixed) == controls
    if details:
        for row in tests:
            print("497 return", *row)
        for row in controls:
            print("497 control", *row)
        print("497 uniform position and difference bounds", error, bound)
    print("497 verified all three projections,", len(tests), "events and 6 controls. Misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
