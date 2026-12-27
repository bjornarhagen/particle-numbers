"""580. Independent field replay and exact classifier or obstruction checks."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay573.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"573-centroid"/"check.py"
SPEC = spec_from_file_location("replay573", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
CASES = [(n, a, s, 139-s) for n in [30, 54] for a, s in [(-5, 68), (0, 73), (3, 66)]]


def replay(key, sign, cells, rate, details):
    m = prior.Moment(cells, rate)
    y, p = m.begin((*key, 1, sign))
    m.charge = m.values(y, p)[0][2]
    m.qerr = 0.
    drift = 0.
    m.advance(y, p, 2, 102)
    data = []
    for q in range(103, 125):
        m.advance(y, p, 2, 1)
        v = m.read(y, p, q/8, 2)
        data.append(v)
        if q in (103, 124):
            z, w = y.copy(), p.copy()
            m.switch(z, w)
            m.advance(z, w, 0, 128-q)
            last = m.read(z, w, 16, 0)
            drift = max(drift, np.max(abs(last-v)))
    assert max(m.qerr, m.drift) < 1e-5 and drift < 1e-6 and m.boundary < 1e-7
    if details:
        print("FD", key, sign, cells, m.qerr, m.drift, drift, m.boundary, flush=True)
    return np.array(data)


def data(name, fields):
    with (ROOT/name).open(newline="") as f:
        reader = csv.reader(f)
        columns = fields.split()
        assert next(reader) == columns
        rows = [tuple(map(int, row)) for row in reader]
    assert all(len(row) == len(columns) for row in rows)
    return rows


def reproduce(key, trials, details):
    assert [t[:5] for t in trials] == [(*key, tick) for tick in range(103, 125)]
    table = np.array([t[5:11] for t in trials])/10**10
    grids = []
    for grid in [(16, 128), (24, 256)]:
        a, b = [replay(key, sign, *grid, details) for sign in (1, -1)]
        grids.append(np.hstack((a, b)))
        x, y = (arr[:, 2]+9.68*arr[:, 1]-3*arr[:, 0]+6.6026 for arr in (a, b))
        for p, m, t in zip(x, y, trials, strict=True):
            assert (p > 0, m > 0, p > m) == (t[11] > 0, t[12] > 0, t[11] > t[12])
    x, y = grids
    errors = [np.max(abs(z)) for z in (x-table, y-table, x-y)]
    assert max(errors) < 1e-6
    if details:
        print(key, "replay errors", errors)


def witnesses(vectors):
    # Solve for positive weights summing to one by rational elimination.
    n = len(vectors)
    rows = [list(map(Fraction, r)) + [Fraction(0)] for r in zip(*vectors, strict=True)]
    rows.append([Fraction(1)]*(n+1))
    for c in range(n):
        pivot = next(i for i in range(c, len(rows)) if rows[i][c])
        rows[c], rows[pivot] = rows[pivot], rows[c]
        rows[c] = [v/rows[c][c] for v in rows[c]]
        for i, row in enumerate(rows):
            if i != c:
                rows[i] = [u-row[c]*v for u, v in zip(row, rows[c], strict=True)]
    weights = [row[-1] for row in rows[:n]]
    assert min(weights) > 0 and sum(weights) == 1
    for axis in zip(*vectors, strict=True):
        assert sum(x*y for x, y in zip(axis, weights, strict=True)) == 0
    return weights


def volume(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def difference(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def robust(points, paired, radius):
    assert len(points) == 5-paired
    for j in range(len(points)):
        left = points[:j]+points[j+1:]
        if not paired:
            left = [difference(left[0], v) for v in reversed(left[1:])]
        sign = volume(*left)
        assert sign
        # Determinants are affine in each entry. Bound on the full box.
        corners = [[tuple(x+offset for x, offset in zip(row, vertex, strict=True))
                    for vertex in product([-2*radius, 2*radius], repeat=3)] for row in left]
        assert all(volume(*mat)*sign > 0 for mat in product(*corners))


def proof(table, scope, key, paired, line, details):
    assert line[:3] == (scope, key, paired)
    subset = {}
    for i, t in enumerate(table, 1):
        if [0, t[0], t[1], CASES.index(t[:4])+1, t[4]][scope] == key:
            subset[i] = t
    s, t = zip(*(row[-2:] for row in subset.values()), strict=True)
    summary = (len(s), sum(v > 0 for v in s), sum(v <= 0 for v in t),
               sum(x > y for x, y in zip(s, t, strict=True)))
    assert summary == line[3:7]
    ok, u, v, w, b = line[7:12]
    selector, radius = line[12:17], line[17]
    assert ok in (0, 1) and radius >= 0
    points = {}
    for j, row in subset.items():
        if paired:
            points[j] = difference(row[5:8], row[8:11])
        else:
            points[j] = row[5:8]
            points[-j] = row[8:11]
    if ok:
        assert not any(selector) and (not paired or b == 0)
        bound = (abs(u)+abs(v)+abs(w))*radius*(1+paired)
        for j, (a, y, z) in points.items():
            value = a*u+y*v+z*w+b
            assert (value if j > 0 else -value) > bound
    else:
        assert (u, v, w, b) == (0, 0, 0, 0)
        refs = [j for j in selector if j]
        assert list(selector[:len(refs)]) == refs and 0 < len(refs) <= 5-paired
        assert len(set(refs)) == len(refs)
        oriented = [points[j] if paired else
                    tuple(x if j > 0 else -x for x in (*points[j], 1)) for j in refs]
        weights = witnesses(oriented)
        if radius:
            robust([points[j] for j in refs], paired, radius)
        if details:
            print("witness", scope, key, paired, refs, list(map(float, weights)), radius)


def verify():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    trials = data("tests.csv",
                  "den a signal reference tick Aplus Bplus Kplus Aminus Bminus Kminus Splus Sminus")
    checks = data("controls.csv",
                  "scope key paired size plus minus ordered separable u v w b i j k l m radius")
    assert len(trials) == 132 and len(checks) == 68
    for row in trials:
        for i in range(2):
            a, b, k = row[5+3*i:8+3*i]
            cost = k-3*a+Fraction(242, 25)*b+66026000000
            assert row[11+i] == 100*cost
    keys = [[0], [30, 54], [-5, 0, 3], range(1, 7), range(103, 125)]
    tasks = [(scope, k, mode) for scope, items in enumerate(keys)
             for k in items for mode in (0, 1)]
    for setting, row in zip(tasks, checks, strict=True):
        proof(trials, *setting, row, details)
    for i, case in enumerate(CASES):
        reproduce(case, trials[i*22:i*22+22], details)
    print("580 verified 132 pairs and 68 separation tests")


if __name__ == "__main__":
    verify()
