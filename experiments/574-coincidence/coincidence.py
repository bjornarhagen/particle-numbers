"""574. Two launch products, one adjustable pulse, one release."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source571.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"571-joint"/"joint.py"
SPEC = spec_from_file_location("source571", SOURCE)
joint = module_from_spec(SPEC)
SPEC.loader.exec_module(joint)
N = 96/11
PREC = 10**12
CODES = [i*(PREC//400) for i in range(282, 307)]


def diff(raw):
    return raw[:2]-raw[2:]


class Run:
    def __init__(self, level):
        self.level = level
        self.solver = joint.pair.source.Invariants(level)
        self.prep = joint.pair.stepper(self.solver, 128*level)
        self.step = joint.pair.stepper(self.solver, 512)
        self.charge = 0.

    def observe(self):
        vector = []
        rates = []
        for j in (0, 1):
            state = self.state[:, j]
            self.solver.sample(state, 2, self.start[j], N)
            (a, b, c), flux = self.solver.quantities(state)
            self.charge = max(self.charge, abs(c/self.initial[j]-1))
            vector.extend([a/abs(c), b/abs(c)])
            rates.append(flux/abs(c))
        return np.array(vector), rates[0]-rates[1]

    def launch(self, alpha):
        m = self.solver
        self.state = np.stack([m.launch((N, 0, alpha*100, 66, 1, r))
                               for r in (1, -1)], axis=1)
        self.start = [m.energy(self.state[:, i], 2) for i in (0, 1)]
        self.initial = [m.quantities(self.state[:, i])[0][2] for i in (0, 1)]
        for _ in range(14*128*self.level):
            self.prep(self.state)

    def trace(self, alpha):
        self.launch(alpha)
        rows = [self.observe()[0]]
        for k in range(1024):
            self.step(self.state)
            rows.append(self.observe()[0])
        return np.array(rows)

    def direct(self, q, alpha):
        assert 14 <= q <= 16 and .705 <= alpha <= .765
        self.launch(alpha)
        steps = int(512*(q-14))
        for _ in range(steps):
            self.step(self.state)
        remaining = q-(14+steps/512)
        if remaining:
            joint.pair.stepper(self.solver, 1/remaining)(self.state)
        detector = N*(self.state[1::2, 0, ::self.level]-self.state[1::2, 1, ::self.level])
        return (*self.observe(), np.sqrt(np.sum(abs(detector)**2)/8))

    def search(self, start):
        point = np.array(start)
        best = []
        for k in range(9):
            q, alpha = point
            vector, velocity, detector = self.direct(q, alpha)
            value = diff(vector)
            size = np.linalg.norm(value)
            best.append((size, float(q), float(alpha)))
            print("Newton", k, point, value, size, flush=True)
            if k == 8 or size < 1e-12:
                break
            h = 1e-5 if alpha <= .75 else -1e-5
            partial = (diff(self.direct(q, alpha+h)[0])-value)/h
            jacobian = np.column_stack((velocity, partial))
            if abs(np.linalg.det(jacobian)) < 1e-12:
                print("singular Jacobian")
                break
            step = np.linalg.solve(jacobian, value)
            for power in range(24):
                trial = point-step*2.**(-power)
                if 14 <= trial[0] <= 16 and .705 <= trial[1] <= .765:
                    point = trial
                    break
            else:
                print("step leaves box")
                break
        _, q, alpha = min(best)
        acode, tick = round(PREC*alpha), round(PREC*q)
        vector, velocity, detector = self.direct(tick/PREC, acode/PREC)
        row = (1, acode, tick, *vector, np.linalg.norm(diff(vector)), detector)
        print("direct", self.level, row, flush=True)
        return row

    def run(self):
        traces = {}
        rows = []
        for code in CODES:
            raw = self.trace(code/PREC)
            traces[code] = raw
            gaps = np.linalg.norm(raw[:, :2]-raw[:, 2:], axis=1)
            j = int(np.argmin(gaps))
            q = 14+j/512
            rows.append((0, code, round(q*PREC), *raw[j], gaps[j], 0))
        for stride in (4, 2, 1):
            edges = joint.boundary(traces, CODES[::stride], stride)
            winding, gap = joint.winding(edges)
            print("winding", self.level, stride, winding, gap, flush=True)
        controls = [(a, t*PREC//32768, *raw) for _, a, t, *raw in edges]
        best = min(rows, key=lambda row: row[7])
        rows.append(self.search([best[2]/PREC, best[1]/PREC]))
        solver = self.solver
        print("energy, charge, edge", solver.balance, self.charge, solver.edge,
              "maximum A", max(np.max(v[:, ::2]) for v in traces.values()))
        assert solver.balance < 1e-5 and self.charge < 1e-5 and solver.edge < 1e-7
        assert len(rows) == 26 and len(controls) == 2096
        return rows, controls, winding, traces


def write(name, names, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(names.split())
        out.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    low, _, w, first = Run(1).run()
    high, boundary, v, second = Run(2).run()
    assert w == v
    error = max(np.max(abs(first[k]-second[k])) for k in CODES)
    print("largest change", error)
    assert error < 1e-6
    for row, ref in zip(low, high, strict=True):
        assert max(abs(row[i]-ref[i])/PREC for i in (1, 2)) < 1e-5
        if row[0] == 0:
            assert np.max(abs(np.subtract(row[3:], ref[3:]))) < 1e-6
    output = [(*row[:3], *(round(PREC*x) for x in row[3:])) for row in high]
    labels = "alpha q Aplus Bplus Aminus Bminus"
    write("tests.csv", "stage "+labels+" distance detector", output)
    write("controls.csv", labels, boundary)
