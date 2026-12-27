"""574. Finite differences in space and in both root coordinates."""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
from math import hypot
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay571.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"571-joint"/"check.py"
SPEC = spec_from_file_location("replay571", SOURCE)
joint = module_from_spec(SPEC)
SPEC.loader.exec_module(joint)
UNIT = 10**12
LEVELS = [705000000000+2500000000*i for i in range(25)]


def short(m, state, h):
    # One independent RK4 step on positions and velocities.
    y, v = state
    a = m.field(y, 2)
    v2 = v+h*a/2
    b = m.field(y+h*v/2, 2)
    v3 = v+h*b/2
    c = m.field(y+h*v2/2, 2)
    v4 = v+h*c
    d = m.field(y+h*v3, 2)
    return y+h*(v+2*v2+2*v3+v4)/6, v+h*(a+2*b+2*c+d)/6


def size(row):
    return hypot(row[0]-row[2], row[1]-row[3])


def difference(row):
    return row[:2]-row[2:]


class Replay:
    def __init__(self, grid):
        self.grid = grid
        self.largest = np.zeros(3)

    def begin(self, alpha):
        key = (96/11, 0, 100*alpha, 66)
        self.sims = [joint.base.Branch(key, sign, self.grid) for sign in (1, -1)]

    def sample(self, fields):
        values = np.concatenate([run.measure(y) for run, y in zip(self.sims, fields)])
        for run in self.sims:
            self.largest = np.maximum(self.largest, (run.drift, run.charge, run.boundary))
        return values

    def curve(self, alpha):
        self.begin(alpha)
        states = [m.fields for m in self.sims]
        rows = [self.sample(states)]
        for i in range(1024):
            for m in self.sims:
                m.step(m.fields, 512)
            rows.append(self.sample(states))
        return np.array(rows)

    def direct(self, q, alpha, dt=0.):
        self.begin(alpha)
        count = int((q-14)*512)
        tail = q-14-count/512
        states, detectors = [], []
        for run in self.sims:
            for _ in range(count):
                run.step(run.fields, 512)
            state = short(run, run.fields, tail)
            states.append(state)
            detectors.append(np.array([z[1, ::run.sample] for z in state]))
        detector = np.linalg.norm(detectors[0]-detectors[1])/np.sqrt(8)
        raw = self.sample(states)
        later = None
        if dt:
            later = self.sample([short(m, y, dt) for m, y in zip(self.sims, states)])
        return raw, detector, later

    def minimize(self, curves):
        start = []
        for code, trace in curves.items():
            dist, j = min((size(row), j) for j, row in enumerate(trace))
            start.append((dist, 14+j/512, code/UNIT))
        _, q, alpha = min(start)
        best = []
        for iteration in range(9):
            dt = 1e-5 if q < 15.9 else -1e-5
            row, _, shifted = self.direct(q, alpha, dt)
            best.append((size(row), q, alpha))
            if iteration == 8 or size(row) < 1e-12:
                break
            da = 1e-5 if alpha < .76 else -1e-5
            higher = self.direct(q, alpha+da)[0]
            x, y = difference(row)
            a, c = difference(shifted-row)/dt
            b, d = difference(higher-row)/da
            det = a*d-b*c
            if abs(det) < 1e-12:
                print("unresolved singular step")
                break
            q = min(16., max(14., q-(x*d-y*b)/det))
            alpha = min(.765, max(.705, alpha-(y*a-x*c)/det))
        return min(best)

    def validate(self, tests, controls, details):
        expected, clearance = joint.analyze([item[2:] for item in controls])
        curves = {}
        for code, data in zip(LEVELS, tests[:-1], strict=True):
            trace = self.curve(code/UNIT)
            curves[code] = trace
            j = min(range(1025), key=lambda i: size(trace[i]))
            assert data[:3] == [0, code, (14*512+j)*UNIT//512] and data[-1] == 0
            observed = np.array([*trace[j], size(trace[j])])
            assert np.max(abs(np.array(data[3:8])/UNIT-observed)) < 1e-6
            if details:
                print(self.grid, code, j, size(trace[j]), flush=True)
        perimeter = []
        for key, row in zip(joint.path(LEVELS), controls, strict=True):
            code, j = key
            assert row[:2] == [code, (14*512+j)*UNIT//512]
            vector = curves[code][j]
            assert np.max(abs(vector-np.array(row[2:])/1e10)) < 1e-6
            perimeter.append(tuple(map(int, np.rint(vector*1e10))))
        winding, gap = joint.analyze(perimeter)
        assert winding == expected and abs(gap-clearance) < 1e-6
        best, time, pulse = self.minimize(curves)
        stage, alpha, point, *values = tests[-1]
        q, a = point/UNIT, alpha/UNIT
        assert stage == 1 and 14 <= q <= 16 and .705 <= a <= .765
        assert max(abs(q-time), abs(a-pulse)) < 1e-5
        raw, detector, _ = self.direct(q, a)
        calculated = np.array([*raw, size(raw), detector])
        assert np.max(abs(calculated-np.array(values)/UNIT)) < 1e-6
        assert np.all(self.largest < [1e-5, 1e-5, 1e-7])
        if details:
            print(self.grid, "winding", winding, gap, "own root", time, pulse, best)
            print("direct", q, a, calculated, "drift", self.largest, flush=True)
        print("574", self.grid, "direct residual", size(raw),
              "detector", detector, "predictions", winding == 1, gap > .0004,
              .73 <= a <= .75, size(raw) < 1e-8, detector > .001, flush=True)
        return curves, calculated, (time, pulse)


def verify(details):
    header = "alpha q Aplus Bplus Aminus Bminus"
    trials = joint.read(ROOT/"tests.csv", "stage "+header+" distance detector")
    controls = joint.read(ROOT/"controls.csv", header)
    assert len(trials) == 26 and len(controls) == 2096
    low, x, guess = Replay((16, 128)).validate(trials, controls, details)
    high, y, other = Replay((24, 256)).validate(trials, controls, details)
    change = max(np.max(abs(low[k]-high[k])) for k in LEVELS)
    assert change < 1e-6 and np.max(abs(x-y)) < 1e-6
    assert np.max(abs(np.subtract(guess, other))) < 1e-5
    print("574 verified 26 direct readings and 2096 perimeter nodes", "change", change)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
