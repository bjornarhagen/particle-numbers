"""571. Independent scaled replay, orientation, and exact segment checks."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import hypot
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay568.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"568-shared"/"check.py"
SPEC = spec_from_file_location("replay568", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
UNITS = 786432
GRID = [i*2048 for i in range(12, 49)]
START = 14*32768


def simulate(code, grid, target=None):
    key = (UNITS/code, 0, 73, 66)
    launches = [base.Branch(key, s, grid) for s in (1, -1)]
    trace = []
    extra = {}

    def measure(fields):
        return np.concatenate([m.measure(state) for m, state in zip(launches, fields)])

    fields = [m.fields for m in launches]
    for j in range(1025):
        raw = measure(fields)
        trace.append(raw)
        if target is not None and abs(j*64-target) < 4*64:
            extra[j*64] = raw
            if j < 1024:
                local = [tuple(v.copy() for v in z) for z in fields]
                for h in range(1, 64):
                    for m, state in zip(launches, local):
                        m.step(state, 32768)
                    extra[j*64+h] = measure(local)
        if j < 1024:
            for m in launches:
                m.step(m.fields, 512)
    for m in launches:
        assert max(m.charge, m.drift) < 1e-5 and m.boundary < 1e-7

    def norm(row):
        return hypot(row[0]-row[2], row[1]-row[3])

    if target is not None:
        best = min(range(1025), key=lambda i: norm(trace[i]))
        assert abs(best*64-target) < 2*64
        span = range(max(0, best-1)*64, min(1024, best+1)*64+1)
        closest = min(span, key=lambda i: norm(extra[i]))
        assert abs(closest-target)/32768 < 1e-4
        assert abs(norm(extra[closest])-norm(extra[target])) < 1e-6
        return np.array(trace), extra[target]
    return np.array(trace), None


def zero(y):
    v = list(np.flatnonzero(y == 0))
    for i in np.flatnonzero(np.sign(y[:-1])*np.sign(y[1:]) < 0):
        v.append(i+abs(y[i])/(abs(y[i])+abs(y[i+1])))
    return [14+x/512 for x in v]


def metrics(trace):
    diff = trace[:, :2]-trace[:, 2:]
    A, B = [zero(v) for v in diff.T]
    _, a, b = min(((abs(x-y), x, y) for x in A for y in B), default=(0., 0., 0.))
    best = min((hypot(*v), i) for i, v in enumerate(diff))
    for i, ((x, y), (z, w)) in enumerate(zip(diff[:-1], diff[1:])):
        m = x*(x-z)+y*(y-w)
        n = z*(z-x)+w*(w-y)
        if m > 0 and n > 0:
            best = min(best, (abs(x*w-y*z)/hypot(x-z, y-w), i+m/(m+n)))
    return len(A), len(B), a, b, a-b, 14+best[1]/512, best[0]


def path(keys):
    # Give both q edges their corners instead of ending on open intervals.
    return ([(keys[0], j) for j in range(1025)]
            +[(k, 1024) for k in keys[1:-1]]
            +[(keys[-1], j) for j in range(1024, -1, -1)]
            +[(k, 0) for k in keys[-2:0:-1]])


def analyze(samples):
    # Signed crossings of the vertical ray. Use exact rational
    # projection parameters to find the minimum on each segment.
    points = [(a-c, b-d) for a, b, c, d in samples]
    score = 0
    minimum = min(x*x+y*y for x, y in points)
    for j, (x, y) in enumerate(points):
        a, b = points[j-1]
        dx, dy = x-a, y-b
        if min(a, x) <= 0 < max(a, x):
            if b+dy*Fraction(-a, dx) > 0:
                score += 1 if dx < 0 else -1
        if dx or dy:
            t = Fraction(-dx*a-dy*b, dx*dx+dy*dy)
            if 0 < t < 1:
                minimum = min(minimum, (a+t*dx)**2+(b+t*dy)**2)
    assert minimum > 0
    return score, float(minimum)**.5/1e10


def read(name, names):
    with (ROOT/name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == names.split()
        result = [list(map(int, row)) for row in table]
    assert all(len(row) == len(names.split()) for row in result)
    return result


def check_values(a, b):
    assert tuple(a[:2]) == tuple(b[:2])
    assert abs(a[-1]-b[-1]) < 1e-6
    assert np.max(abs(np.subtract(a[2:6], b[2:6]))) < 1e-4


def verify(details):
    tests = read("tests.csv", "stage code numA numB qA qB gap qmin dmin")
    controls = read("controls.csv", "stage code tick Aplus Bplus Aminus Bminus")
    assert len(controls) == 2121
    polygon = controls[:-1]
    turn, clearance = analyze([row[3:] for row in polygon])
    assert len(tests) == (48 if turn else 37)
    assert controls[-1][0] == (11 if turn else -1)
    if details:
        print("saved polygon", turn, clearance)
    data = iter(tests)
    all_traces = [{}, {}]
    grids = [(16, 128), (24, 256)]
    change = 0.

    def include(stage, code):
        nonlocal change
        row = next(data)
        assert row[:2] == [stage, code]
        expected = row[2:4]+[x/1e8 for x in row[4:]]
        target = controls[-1][2]-START if stage == 11 else None
        scores = []
        for traces, grid in zip(all_traces, grids):
            traces[code], nearest = simulate(code, grid, target)
            scores.append(metrics(traces[code]))
            check_values(scores[-1], expected)
            if target is not None:
                assert controls[-1][1] == code
                assert np.max(abs(nearest-np.array(controls[-1][3:])/1e10)) < 1e-6
        check_values(*scores)
        change = max(change, np.max(abs(all_traces[0][code]-all_traces[1][code])))
        assert change < 1e-6
        if details:
            print(stage, code, scores[-1], flush=True)

    def winding(keys):
        values = []
        for records in all_traces:
            point = (np.rint(records[k][i]*1e10) for k, i in path(keys))
            values.append(analyze([tuple(map(int, row)) for row in point]))
        assert values[0][0] == values[1][0]
        assert abs(values[0][1]-values[1][1]) < 1e-6
        return values[1]

    for code in GRID:
        include(0, code)
    for row, (code, i) in zip(polygon, path(GRID), strict=True):
        assert row[:3] == [0, code, START+i*64]
        for traces in all_traces:
            assert np.max(abs(traces[code][i]-np.array(row[3:])/1e10)) < 1e-6
    value, gap = winding(GRID)
    assert value == turn and abs(gap-clearance) < 1e-6
    if turn:
        u, v = next((i, j) for i, j in zip(GRID[:-1], GRID[1:]) if winding([i, j])[0])
        for stage in range(1, 11):
            h = (u+v)//2
            include(stage, h)
            if winding([u, h])[0]:
                v = h
            else:
                assert winding([h, v])[0]
                u = h
        include(11, (u+v)//2)
    else:
        for traces in all_traces:
            hits = []
            for k in GRID:
                v = traces[k]
                hits.extend((x, j, k) for j, x in
                            enumerate(np.linalg.norm(v[:, :2]-v[:, 2:], axis=1)))
            best, j, k = min(hits)
            saved = np.array(controls[-1][3:])/1e10
            assert controls[-1][:3] == [-1, k, START+j*64]
            assert np.max(abs(traces[k][j]-saved)) < 1e-6
            if details:
                print("closest node", k/UNITS, 14+j/512, best)
    if details:
        print("refinement", change)
    print("571 verified", len(tests), "traces and", len(controls), "controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
