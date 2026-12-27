"""580. Transfer a shifted moment and test all affine projections exactly."""

import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"source573.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"573-centroid"/"centroid.py"
SPEC = spec_from_file_location("source573", SOURCE)
moment = module_from_spec(SPEC)
SPEC.loader.exec_module(moment)
SETTINGS = [(n, *p) for n in (30, 54) for p in moment.source.CASES]
UNIT = 10**10
CENTER = (236*10**8, -212*10**8, 21*UNIT)


def run(key, level):
    m = moment.source.Invariants(level)
    rate = 128*level
    step = moment.stepper(m, rate, 2)
    free = moment.stepper(m, rate, 0)
    qerr, drift = 0., 0.
    rows = np.empty((22, 6))
    for i, sign in enumerate((1, -1)):
        y = m.launch((*key, 1, sign))
        start = m.energy(y, 2)
        initial = moment.values(m, y, 0.)[1]
        assert initial < 0
        previous = 0
        for tick in range(103, 125):
            for _ in range((tick-previous)*(rate//8)):
                step(y)
            previous = tick
            m.sample(y, 2, start, key[0])
            value, q = moment.values(m, y, tick/8)
            qerr = max(qerr, abs(q/initial-1))
            rows[tick-103, 3*i:3*i+3] = value
            if tick in (103, 124):
                z = y.copy()
                off = start+m.work(y)
                for _ in range((128-tick)*(rate//8)):
                    free(z)
                m.sample(z, 0, off, key[0])
                later, q = moment.values(m, z, 16.)
                drift = max(drift, max(abs(later-value)))
                qerr = max(qerr, abs(q/initial-1))
    print(level, key, "energy, Q, edge, free", m.balance, qerr, m.edge, drift, flush=True)
    assert max(m.balance, qerr) < 1e-5 and m.edge < 1e-7 and drift < 1e-6
    return rows


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def delta(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def minor(matrix, i, j):
    return [row[:j]+row[j+1:] for k, row in enumerate(matrix) if k != i]


def det(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    if len(matrix) == 2:
        (a, b), (c, d) = matrix
        return a*d-c*b
    return sum((-1)**j*v*det(minor(matrix, 0, j)) for j, v in enumerate(matrix[0]))


def interior(points):
    # Orthogonal projection of zero onto the affine span by Cramer's rule.
    if len(points) == 1:
        return dot(points[0], points[0]), points[0]
    x = points[0]
    edges = [delta(y, x) for y in points[1:]]
    matrix = [[dot(v, w) for w in edges] for v in edges]
    d = det(matrix)
    assert d > 0
    rhs = [-dot(v, x) for v in edges]
    coeff = [det(matrix[:j]+[rhs]+matrix[j+1:]) for j in range(len(edges))]
    coeff.insert(0, d-sum(coeff))
    if min(coeff) <= 0:
        return None
    u = tuple(dot(col, coeff) for col in zip(*points, strict=True))
    return Fraction(dot(u, u), d*d), u


def separate(rows, start):
    # Origin in the signed hull, or a strictly separating projection.
    active = (start,)
    p = rows[start]
    while any(p):
        score, worst = min((dot(p, x), k) for k, x in rows.items())
        if score > 0:
            return p, ()
        # The new closest face must use worst. Consider every such face.
        candidates = []
        for n in range(len(active)+1):
            for face in combinations(active, n):
                key = face+(worst,)
                trial = interior([rows[i] for i in key])
                if trial:
                    candidates.append((*trial, key))
        _, p, active = min(candidates)
    return None, active


def stable(tuples, paired):
    # Deleting each point gives a determinant that must preserve its sign.
    if len(tuples) != 5-paired:
        return 0
    checks = []
    for i in range(len(tuples)):
        m = tuples[:i]+tuples[i+1:]
        if not paired:
            m = [delta(v, m[0]) for v in m[1:]]
        linear = sum(abs(det(minor(m, a, b))) for a in range(3) for b in range(3))
        square = 2*sum(abs(z) for row in m for z in row)
        checks.append((abs(det(m)), linear, square))
    assert min(row[0] for row in checks) > 0

    def holds(t):
        r = 2*t
        return all(r*(a+r*(b+r*6)) < value for value, a, b in checks)

    lo, hi = 0, UNIT
    while hi-lo > 1:
        mid = (lo+hi)//2
        if holds(mid):
            lo = mid
        else:
            hi = mid
    return lo


def positive(direction, points, paired):
    # Recenter the threshold between the closest projected opposite points.
    a, b, c = direction[:3]
    normal = (a*100, b*100, c)
    best = None
    for power in range(9):
        scale = max(map(abs, normal))
        trial = tuple(round(Fraction(z*10**power, scale)) for z in normal)
        if power == 8:
            trial = normal
        low = min(dot(trial, row) for i, row in points.items() if i > 0)
        high = max((dot(trial, row) for i, row in points.items() if i < 0), default=0)
        if low <= high:
            continue
        if paired:
            v = (*trial, 0)
            gap = low
        else:
            v = (*(2*z for z in trial), -high-low)
            gap = low-high
        radius = (gap-1)//((paired+1)*sum(map(abs, v[:3])))
        div = gcd(*v)
        v = tuple(x//div for x in v)
        if best is None or radius > best[0]:
            best = radius, v
    assert best is not None
    return best


def decide(group, paired):
    raw, vectors = {}, {}
    for j, line in group.items():
        x, y = line[5:8], line[8:11]
        if paired:
            a, b, c = raw[j] = delta(x, y)
            vectors[j] = (100*a, 100*b, c)
        else:
            for sign, row in ((1, x), (-1, y)):
                raw[sign*j] = row
                a, b, c = delta(row, CENTER)
                vectors[sign*j] = tuple(sign*v for v in (100*a, 100*b, c, UNIT))

    records = []
    labels = list(vectors)
    stride = max(1, len(labels)//12)
    for j in labels[::stride]:
        normal, active = separate(vectors, j)
        if normal:
            radius, coeff = positive(normal, raw, paired)
        else:
            radius = stable([raw[k] for k in active], paired)
            coeff = (0,)*4
        records.append((radius, int(bool(normal)), *coeff, *active, *((0,)*(5-len(active)))))
    assert len({r[1] for r in records}) == 1
    largest = max(records)
    return (*largest[1:], largest[0])


def groups(data):
    def subset(k, n):
        return {j: row for j, row in data.items() if row[k] == n}

    yield 0, 0, data
    for n in (30, 54):
        yield 1, n, subset(0, n)
    for a in (-5, 0, 3):
        yield 2, a, subset(1, a)
    for i, key in enumerate(SETTINGS, 1):
        yield 3, i, {j: row for j, row in data.items() if row[:4] == key}
    for tick in range(103, 125):
        yield 4, tick, subset(4, tick)


def controls(data):
    for scope, key, group in groups(data):
        plus = sum(x[-2] > 0 for x in group.values())
        minus = sum(x[-1] <= 0 for x in group.values())
        ordered = sum(x[-2] > x[-1] for x in group.values())
        for task in (0, 1):
            value = decide(group, task)
            print(scope, key, task, "correct", plus, minus, ordered,
                  "separable", value[0], "radius", value[-1]/UNIT, flush=True)
            yield (scope, key, task, len(group), plus, minus, ordered, *value)


def score(a, b, k):
    return 100*k-300*a+968*b+6602600000000


def save():
    tests = {}
    for key in SETTINGS:
        low, high = (run(key, level) for level in (1, 2))
        diff = np.max(abs(low-high))
        assert diff < 1e-6
        print(key, "refinement", diff)
        for t, row in enumerate(high, 103):
            v = tuple(round(x*UNIT) for x in row)
            tests[len(tests)+1] = (*key, t, *v, score(*v[:3]), score(*v[3:]))
    labels = "den a signal reference tick Aplus Bplus Kplus Aminus Bminus Kminus Splus Sminus"
    fields = "scope key paired size plus minus ordered separable u v w b i j k l m radius"
    outcomes = list(controls(tests))
    assert len(tests) == 132 and len(outcomes) == 68
    for name, header, table in [("tests.csv", labels, tests.values()),
                                ("controls.csv", fields, outcomes)]:
        with (HERE/name).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(header.split())
            out.writerows(table)
        print(name, len(table), flush=True)


if __name__ == "__main__":
    save()
