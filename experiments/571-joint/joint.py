"""571. Winding over one physical amplitude and a single common release time."""

import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source568.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"568-shared"/"shared.py"
SPEC = spec_from_file_location("source568", SOURCE)
pair = module_from_spec(SPEC)
SPEC.loader.exec_module(pair)
STRENGTH = 384*2048
RATE = 512
END = 2*RATE
TICK = 32768
ZOOM = TICK//RATE
SCALE = 10**10


def code4(v):
    return tuple(round(x*SCALE) for x in v)


def distance(row):
    return np.linalg.norm(row[:2]-row[2:])


def solve(code, level, direct=False):
    m = pair.source.Invariants(level)
    n = STRENGTH/code
    y = np.stack([m.launch((n, 0, 73, 66, 1, sign)) for sign in (1, -1)], axis=1)
    start = [m.energy(y[:, i], 2) for i in (0, 1)]
    charge = [m.quantities(y[:, i])[0][2] for i in (0, 1)]
    drift = 0.

    def observe(state):
        nonlocal drift
        out = []
        for i in (0, 1):
            field = state[:, i]
            m.sample(field, 2, start[i], n)
            a, b, c = m.quantities(field)[0]
            drift = max(drift, abs(c/charge[i]-1))
            out.extend((a/abs(c), b/abs(c)))
        return np.array(out)

    prep = pair.stepper(m, 128*level)
    for _ in range(14*128*level):
        prep(y)
    step = pair.stepper(m, RATE)
    trace = []
    best = np.inf
    for k in range(END+1):
        if k:
            if direct:
                prior = y.copy()
            step(y)
        row = observe(y)
        trace.append(row)
        if direct and distance(row) < best:
            best = distance(row)
            selected = k
            snapshots = [y.copy()]
            if k:
                snapshots.insert(0, prior)

    closest = None
    if direct:
        read = {}
        step = pair.stepper(m, TICK)
        for i, state in zip(range(max(0, selected-1), min(END, selected+1)), snapshots):
            read[i*ZOOM] = trace[i]
            for tick in range(i*ZOOM+1, (i+1)*ZOOM):
                step(state)
                read[tick] = observe(state)
            read[(i+1)*ZOOM] = trace[i+1]
        winner = min(read, key=lambda t: (distance(read[t]), t))
        closest = (14*TICK+winner, read[winner])
    assert m.balance < 1e-5 and drift < 1e-5 and m.edge < 1e-7
    return np.asarray(trace), closest, (m.balance, drift, m.edge)


def crossings(values):
    result = []
    for k, (a, b) in enumerate(zip(values[:-1], values[1:])):
        if a == 0:
            result.append(14+k/RATE)
        if a*b < 0:
            result.append(14+(k+a/(a-b))/RATE)
    if values[-1] == 0:
        result.append(16.)
    return result


def tests(trace):
    g = trace[:, :2]-trace[:, 2:]
    A, B = map(crossings, g.T)
    _, a, b = min(((abs(x-y), x, y) for x in A for y in B), default=(0., 0., 0.))
    x = g[:-1]
    r = g[1:]-x
    norm = np.sum(r*r, axis=1)
    assert np.min(norm) > 0
    step = np.clip(-np.sum(x*r, axis=1)/norm, 0., 1.)
    distances = np.linalg.norm(x+r*step[:, None], axis=1)
    j = np.argmin(distances)
    return len(A), len(B), a, b, a-b, 14+(j+step[j])/RATE, distances[j]


def boundary(traces, keys, stride=1):
    # Counterclockwise in the (q,b) plane, one vertex per sample.
    lo, hi = keys[0], keys[-1]
    coords = ([(lo, t) for t in range(0, END, stride)]
              +[(k, END) for k in keys[:-1]]
              +[(hi, t) for t in range(END, 0, -stride)]
              +[(k, 0) for k in keys[:0:-1]])
    return [(0, k, 14*TICK+t*ZOOM, *code4(traces[k][t])) for k, t in coords]


def winding(controls):
    points = [(a-c, b-d) for _, _, _, a, b, c, d in controls]
    score = 0
    d2 = min(x*x+y*y for x, y in points)
    for (a, b), (c, d) in zip(points, points[1:]+points[:1]):
        cross = a*d-b*c
        if b <= 0 < d and cross > 0:
            score += 1
        if d <= 0 < b and cross < 0:
            score -= 1
        v = a*(a-c)+b*(b-d)
        size = (a-c)**2+(b-d)**2
        if 0 < v < size:
            d2 = min(d2, Fraction(cross*cross, size))
    if d2 == 0:
        raise ArithmeticError("unresolved boundary hit")
    return score, float(d2)**.5/SCALE


def run(level):
    rows, traces = {}, {}
    maxima = np.zeros(3)

    def include(k, stage):
        trace, last, errors = solve(k, level, direct=stage == 11)
        maxima[:] = np.maximum(maxima, errors)
        traces[k] = trace
        rows[stage, k] = tests(trace)
        print("strength", level, stage, k, k/STRENGTH,
              "metrics", rows[stage, k], flush=True)
        return last

    grid = list(range(12*2048, 49*2048, 2048))
    for k in grid:
        include(k, 0)
    controls = boundary(traces, grid)
    assert len(controls) == 2120
    for factor in (4, 2, 1):
        turn, clearance = winding(boundary(traces, grid[::factor], factor))
        print("subsample", factor, "winding and clearance", turn, clearance, flush=True)
    if turn:
        def index(a, b):
            return winding(boundary(traces, [a, b]))[0]

        lo, hi = next((u, v) for u, v in zip(grid, grid[1:]) if index(u, v))
        for stage in range(1, 11):
            mid = (lo+hi)//2
            include(mid, stage)
            left, right = index(lo, mid), index(mid, hi)
            assert left+right == index(lo, hi)
            if left:
                hi = mid
            else:
                assert right
                lo = mid
        chosen = (lo+hi)//2
        tick, direct = include(chosen, 11)
        controls.append((11, chosen, tick, *code4(direct)))
        print("direct", chosen/STRENGTH, tick/TICK, direct, distance(direct),
              "passes", .06 <= chosen/STRENGTH <= .10, distance(direct) < 1e-5)
    else:
        k, t = min(((k, t) for k in grid for t in range(END+1)),
                   key=lambda p: (distance(traces[p[0]][p[1]]), p[1], p[0]))
        controls.append((-1, k, 14*TICK+t*ZOOM, *code4(traces[k][t])))
    print("balance, Q, edge", maxima, "A maximum",
          max(np.max(array[:, ::2]) for array in traces.values()), flush=True)
    return rows, controls, traces, turn


def write(file, names, rows):
    with (ROOT/file).open("w", newline="") as handle:
        table = csv.writer(handle, lineterminator="\n")
        table.writerow(names.split())
        table.writerows(rows)
    print(file, len(rows), flush=True)


if __name__ == "__main__":
    low, _, first, w0 = run(1)
    high, controls, second, w1 = run(2)
    assert w0 == w1 and list(low) == list(high)
    error = max(np.max(abs(first[k]-second[k])) for k in first)
    print("refinement", error)
    assert error < 1e-6
    for key, row in high.items():
        other = low[key]
        assert other[:2] == row[:2]
        assert abs(other[6]-row[6]) < 1e-6
        assert max(abs(a-b) for a, b in zip(other[2:6], row[2:6])) < 1e-4
    output = [(*k, *v[:2], *(round(1e8*x) for x in v[2:])) for k, v in high.items()]
    write("tests.csv", "stage code numA numB qA qB gap qmin dmin", output)
    write("controls.csv", "stage code tick Aplus Bplus Aminus Bminus", controls)
