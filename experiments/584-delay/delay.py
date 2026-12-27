"""Free carrier traces and midpoint tests for finite contacts."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source581.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"581-output"/"output.py"
SPEC = spec_from_file_location("source581", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
launch = base.prior
GRID = (0, *range(1840, 2817))
THRESHOLD = .001045


def schedule(n):
    if n <= 18*128:
        return (4, 8) if n % 2 == 0 else ()
    if n % 128 == 64:
        return (127, 128, 129)
    return (128,) if n % 64 == 32 else ()


def crossings(rows, q):
    # For each sign change print the clock bracket, estimated root and
    # interpolated gaps, including the other channel at the crossing.
    def gaps(row):
        return np.array(row[::2])-np.array(row[1::2])

    for i in (0, 1):
        roots = []
        keys = sorted(rows)
        for n, m in zip(keys, keys[1:]):
            a, b = gaps(rows[n]), gaps(rows[m])
            if (a[i] >= 0) != (b[i] >= 0):
                part = a[i]/(a[i]-b[i])
                t = n/128 if n else q
                roots.append((n, m, t+part*(m/128-t), a+(b-a)*part))
        print("channel", i, "crossings", roots)


class Delay(base.Output):
    def monitor(self, y, g, expected):
        self.balance = max(self.balance, abs(self.energy(y, g)-expected)/self.initial)
        far = y[:, abs(self.x) >= 42]
        far[0] -= 1
        self.edge = max(self.edge, np.max(abs(far)))

    def sample_free(self, y, n, sign):
        twice, k = self.coefficients(y)
        v, w = y[1::2]
        derivative = 4*self.dx*np.dot(abs(v)**2, (v.conj()*w).real)
        self.frames[n, sign] = twice/2, k, derivative
        times = schedule(n)
        if not times:
            return
        z = np.zeros_like(y)
        z[0] = 1
        z[1::2] = y[1::2]
        incoming = self.quantities(z)[0][:2]
        previous = 0
        for d in times:
            self.move(z, 2, (d-previous)/64, 2*self.rate)
            previous = d
            self.monitor(z, 2, incoming[0])
            energy, momentum = self.receiver(z)
            left = self.quantities(z)[0][:2]
            error = left+[energy, momentum]-incoming-[self.work(z), 0.]
            self.errors = np.maximum(self.errors, abs(error))
            h = d/64
            score = 4*energy+19*momentum
            answer = 1 if score >= THRESHOLD else -1
            self.controls[n, d, sign] = energy/(2*h*h), momentum/h**4, score, answer

    def trial(self, sign, alpha, q):
        y = self.launch((launch.N, 0, 100*alpha, 66, 1, sign))
        self.initial = self.energy(y, 2)
        self.move(y, 2, 14, 2*self.rate)
        self.move(y, 2, q-14, 512)
        self.monitor(y, 2, self.initial)
        goal = self.initial+self.work(y)-self.receiver(y)[0]
        launch.relay.clear_signal(y)
        for n in GRID:
            if n == GRID[1]:
                self.move(y, 0, n/128-q, 512)
            elif n:
                self.move(y, 0, 1/128, 2*self.rate)
            self.monitor(y, 0, goal)
            self.sample_free(y, n, sign)

    def collect(self):
        self.errors = np.zeros(2)
        for sign in (1, -1):
            self.trial(sign, *launch.parameters())

        def pair(data, key):
            return tuple(v for both in zip(data[key+(1,)], data[key+(-1,)], strict=True)
                         for v in both)

        tests = {(n,): pair(self.frames, (n,)) for n in GRID}
        controls = {(n, d): pair(self.controls, (n, d)) for n in GRID for d in schedule(n)}
        print(self.size, "drift", self.balance, "edge", self.edge, "balances", self.errors,
              flush=True)
        assert len(tests) == 978 and len(controls) == 488
        assert self.balance < 1e-5 and self.edge < 1e-7 and max(self.errors) < 1e-8
        return tests, controls


def report(tests, controls):
    q = launch.parameters()[1]
    print("free", tests[0,])
    crossings({n: row for (n,), row in tests.items()}, q)
    for d in (4, 8):
        rows = {n: v[:4] for (n, k), v in controls.items() if k == d}
        print("duration", d/64)
        crossings(rows, q)
        for step in (0, d):
            delta = np.array([np.array(row)-tests[n+step,][:4] for n, row in rows.items() if n])
            errors = np.max(abs(delta), axis=0)
            gaps = np.max(abs(delta[:, ::2]-delta[:, 1::2]), axis=0)
            print("shift", step, "max", np.maximum(errors[::2], errors[1::2]), "gaps", gaps)
    for d in (127, 128, 129):
        rows = [v for (_, k), v in controls.items() if k == d]
        margins = np.array([(v[4]-THRESHOLD, THRESHOLD-v[5]) for v in rows])
        correct = sum((v[6] == 1)+(v[7] == -1) for v in rows)
        print("duration", d/64, "min margins", margins.min(axis=0), "correct",
              correct, "/", margins.size)


def save(name, columns, data):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        for key, values in sorted(data.items()):
            writer.writerow((*key, *(v if i >= 6 else round(1e14*v)
                                     for i, v in enumerate(values))))
    print(name, len(data))


if __name__ == "__main__":
    coarse, fine = Delay(1).collect(), Delay(2).collect()
    for old, new in zip(coarse, fine):
        change = max(abs(x-y) for k in new for x, y in zip(old[k], new[k], strict=True))
        print("refinement", change)
        assert change < 1e-8
        for k in new:
            for j in (0, 2):
                assert (old[k][j] >= old[k][j+1]) == (new[k][j] >= new[k][j+1])
    report(*fine)
    save("tests.csv", "n Xplus Xminus Kplus Kminus dXplus dXminus", fine[0])
    save("controls.csv", "n d Aplus Aminus Bplus Bminus Splus Sminus answerplus answerminus",
         fine[1])
