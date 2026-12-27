"""568. Two sign products, one common release. Spectral calculation."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source566.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"566-invariants"/"invariants.py"
SPEC = spec_from_file_location("source566", SOURCE)
source = module_from_spec(SPEC)
SPEC.loader.exec_module(source)
wave = source.wave
RATE = 1024
SUB = 32
REFINED = SUB*RATE
NAMES = "den a signal reference"
CASES = [(n, a, s, t) for n in (30, 54) for a, s, t in source.CASES]


def stepper(solver, rate):
    first = 1/((2-2**(1/3))*rate)
    middle = 1/rate-2*first
    long = wave.wave_step(solver.k, first)
    reverse = wave.wave_step(solver.k, middle)

    def step(y):
        wave.kick(y, first/2, 2)
        wave.drift(y, long)
        wave.kick(y, (first+middle)/2, 2)
        wave.drift(y, reverse)
        wave.kick(y, (first+middle)/2, 2)
        wave.drift(y, long)
        wave.kick(y, first/2, 2)

    return step


def solve(level, key):
    solver = source.Invariants(level)
    # Batch both launches, leaving the last axis for the spatial FFT.
    state = np.stack([solver.launch((*key, 1, r)) for r in (1, -1)], axis=1)
    start = [solver.energy(state[:, i], 2) for i in range(2)]
    charge = [solver.quantities(state[:, i])[0][2] for i in range(2)]
    assert min(map(abs, charge)) > 0
    drift = 0.

    def measure(y):
        nonlocal drift
        values = []
        for i in range(2):
            solver.sample(y[:, i], 2, start[i], key[0])
            a, b, c = solver.quantities(y[:, i])[0]
            drift = max(drift, abs(c/charge[i]-1))
            values.extend([a/abs(c), b/abs(c)])
        assert max(values[0], values[2]) < 2.9
        return np.array(values)

    initial = stepper(solver, 128*level)
    for _ in range(14*128*level):
        initial(state)
    step = stepper(solver, RATE)
    refine = stepper(solver, REFINED)
    previous = measure(state)
    records = {0: previous}
    for j in range(2*RATE):
        saved = state.copy()
        step(state)
        current = measure(state)
        d0 = previous[:2]-previous[2:]
        d1 = current[:2]-current[2:]
        if (np.min(np.abs([d0, d1])) <= .0001 or np.any(d0*d1 <= 0)):
            for k in range(1, SUB):
                refine(saved)
                records[j*SUB+k] = measure(saved)
        records[(j+1)*SUB] = current
        previous = current

    assert solver.balance < 1e-5 and drift < 1e-5 and solver.edge < 1e-7
    print("Fourier", solver.size, key, len(records), "energy, charge, edge",
          solver.balance, drift, solver.edge, flush=True)
    return records


def roots(ticks, d, direction):
    found, possible = [], []
    simple = direction*d[0] < -2e-8 and direction*d[-1] > 2e-8
    low = float("inf")
    for i in range(len(ticks)-1):
        start, stop = ticks[i:i+2]
        left, right = d[i:i+2]
        h = (stop-start)/REFINED
        if left == 0:
            found.append(14+start/REFINED)
        if left*right < 0:
            found.append(14+start/REFINED+h*left/(left-right))
        if left*right > 0 and min(abs(left), abs(right)) > 2e-8+620*h*h/8:
            continue
        possible.append((start, stop))
        margin = direction*(right-left)/h-4e-8/h-310*h
        low = min(low, margin)
        simple = simple and margin > 0
    if d[-1] == 0:
        found.append(16.)
    span = (possible[0][0], possible[-1][1]) if possible else (-1, -1)
    return found, span, bool(simple and possible), low


def closest(values):
    coarse = np.array([values[i*SUB] for i in range(2*RATE+1)])
    d = coarse[:, :2]-coarse[:, 2:]
    best = (np.inf, 14.)
    for i, (x, y) in enumerate(zip(d[:-1], d[1:])):
        r = y-x
        v = max(0., min(1., -(x@r)/(r@r))) if r@r else 0.
        pair = np.linalg.norm(x+v*r), 14+(i+v)/RATE
        best = min(best, pair)
    return best


def summary(values):
    ticks = sorted(values)
    raw = np.array([values[i] for i in ticks])
    differences = raw[:, :2]-raw[:, 2:]
    first, a, mono, da = roots(ticks, differences[:, 0], -1)
    second, b, other, db = roots(ticks, differences[:, 1], 1)
    gap, qA, qB = min(((abs(x-y), x, y) for x in first for y in second),
                       default=(-1., -1., -1.))
    distance, q = closest(values)
    print("roots", first, second, "distance", distance, "at", q,
          "secant safety", da, db, flush=True)
    ans = (len(first), len(second), qA, qB, gap, q, distance,
           *a, *b, int(mono and other))
    return ans


def save():
    tests = []
    controls = []
    for key in CASES:
        low = solve(1, key)
        coarse = summary(low)
        high = solve(2, key)
        final = summary(high)
        assert low.keys() == high.keys()
        largest = max(np.max(abs(low[k]-high[k])) for k in high)
        assert largest < 1e-6
        assert coarse[:2] == final[:2] and coarse[7:] == final[7:]
        assert abs(coarse[6]-final[6]) < 1e-6
        assert max(abs(a-b) for a, b in zip(coarse[2:6], final[2:6])) < 1e-4
        print("refinement max", largest, "root windows", final[7:])
        print("predictions", final[:2] == (1, 1), final[2]-final[3] >= .01,
              final[6] > .0005, final[-1], flush=True)
        scaled = [round(x*1e7) if x >= 0 else -1 for x in final[2:7]]
        tests.append((*key, *final[:2], *scaled, *final[7:]))
        for tick in range(14*64, 16*64+1):
            pair = high[(tick-14*64)*(REFINED//64)]
            controls.append((*key, tick, *(round(v*1e9) for v in pair)))

    for file, labels, rows in [
            ("tests.csv", "numA numB qA qB gap qmin dmin loA hiA loB hiB simple", tests),
            ("controls.csv", "tick Aplus Bplus Aminus Bminus", controls)]:
        with (ROOT/file).open("w", newline="") as f:
            table = csv.writer(f, lineterminator="\n")
            table.writerow((NAMES+" "+labels).split())
            table.writerows(rows)
        print(file, len(rows), flush=True)


if __name__ == "__main__":
    save()
