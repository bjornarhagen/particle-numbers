"""Conserved detector readouts, and independent integration of their rates."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source565.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"565-release"/"release.py"
SPEC = spec_from_file_location("source565", SOURCE)
release = module_from_spec(SPEC)
SPEC.loader.exec_module(release)
wave = release.wave
BASE = (30, -5, 68, 71)
CASES = ((-5, 68, 71), (0, 73, 66), (3, 66, 73))
TIMES = (0, 12, 14, 16, 18, 20)
HEADER = "den a signal reference rho q"


class Invariants(release.Release):
    def __init__(self, level):
        super().__init__(level)
        self.dx = 96/self.size
        self.errors = np.zeros(6)

    def quantities(self, y):
        u, v, _, w = y
        dv = np.fft.ifft(1j*self.k*np.fft.fft(v))
        mass = abs(v)**2
        energy = self.dx*np.sum((abs(w)**2+abs(dv)**2+mass)/2+4*mass**2)
        momentum = -self.dx*np.vdot(w, dv).real
        charge = self.dx*np.vdot(v, w).imag
        source = 2*(1-abs(u)**2)*v
        rates = self.dx*np.array([np.vdot(w, source).real, -np.vdot(source, dv).real])
        return np.array([energy, momentum, charge]), rates

    def tick(self, state):
        # 1/32 of a unit under coupling, for Simpson integration of both rates.
        wave.kick(state, self.a/2, 2)
        for step in range(self.rate//32):
            if step:
                wave.kick(state, self.a, 2)
            wave.drift(state, self.long)
            wave.kick(state, (self.a+self.b)/2, 2)
            wave.drift(state, self.reverse)
            wave.kick(state, (self.a+self.b)/2, 2)
            wave.drift(state, self.long)
        wave.kick(state, self.a/2, 2)

    def measure(self, tag):
        n, a, amp, ref, r = tag
        y = self.launch((n, a, amp, ref, 1, r))
        start = self.energy(y, 2)
        initial, prior = self.quantities(y)
        assert initial[2] < 0
        denom = -initial[2]
        reference = initial[:2]/denom
        integral = np.zeros(2)
        values = initial
        previous = 0
        for q in TIMES:
            for _ in range(16*(q-previous)):
                self.tick(y)
                _, mid = self.quantities(y)
                self.tick(y)
                values, rates = self.quantities(y)
                integral += (prior+4*mid+rates)/96
                prior = rates
            previous = q
            self.sample(y, 2, start, n)
            self.errors[:2] = np.maximum(self.errors[:2],
                                          abs(values[:2]-initial[:2]-integral)/denom)
            self.errors[2] = max(self.errors[2], abs(values[2]/initial[2]-1))
            released = values[:2]/abs(values[2])
            copy = y.copy()
            energy = start+self.work(y)
            drift = np.zeros(3)
            for _ in range(4):
                self.evolve(copy, 0, 1)
                self.sample(copy, 0, energy, n)
                obs, _ = self.quantities(copy)
                final = obs[:2]/abs(obs[2])
                changes = (*abs(final-released), abs(obs[2]/values[2]-1))
                drift = np.maximum(drift, changes)
            self.errors[3:] = np.maximum(self.errors[3:], drift)
            self.controls[tag+(q,)] = (*reference, initial[2], *released, *drift)
            if q:
                self.frames[tag+(q,)] = (*final, *(final-reference))
            else:
                assert np.max(abs(final-reference)) < 1e-5

    def collect(self):
        for n, params, r in product((30, 54), CASES, (-1, 1)):
            self.measure((n, *params, r))
        for n in (30, 54):
            zero = [v[:5] for k, v in self.controls.items() if k[0] == n and k[5] == 0]
            assert np.max(np.ptp(zero, axis=0)) < 1e-12
        print(self.size, "energy", self.balance, "edge", self.edge, "rate errors, Q, free",
              self.errors, flush=True)
        assert self.balance < 1e-5 and self.edge < 1e-7 and max(self.errors) < 1e-5
        assert len(self.frames) == 60 and len(self.controls) == 72
        records = {}
        same = self.frames[BASE+(1, 16)]
        opposite = self.frames[BASE+(-1, 16)]
        for k, row in self.frames.items():
            answers = []
            for dims in ((0,), (1,), (0, 1)):
                a = sum((row[i]-same[i])**2 for i in dims)
                b = sum((row[i]-opposite[i])**2 for i in dims)
                answers.append(1 if a <= b else -1)
            records[k] = (*row, *answers)
        return records, self.controls


def report(rows):
    for q in TIMES[1:]:
        group = {k: v for k, v in rows.items() if k[5] == q and (q != 16 or k[:4] != BASE)}
        print("release", q, "of", len(group),
              "correct", [sum(k[4] == v[i] for k, v in group.items()) for i in range(4, 7)])
    for r in (-1, 1):
        print("calibration", r, rows[BASE+(r, 16)])
        group = [v for k, v in rows.items() if k[4] == r]
        print("ranges", [(min(v[i] for v in group), max(v[i] for v in group)) for i in range(2)])
    nearest = min((np.hypot(plus[0]-minus[0], plus[1]-minus[1]), k, m)
                  for k, plus in rows.items() if k[4] == 1
                  for m, minus in rows.items() if m[4] == -1)
    print("nearest", nearest)
    print("q16 smallest larger gap",
          min(max(abs(v[i]-rows[k[:4]+(-1, 16)][i]) for i in (0, 1))
              for k, v in rows.items() if k[4:] == (1, 16)))


def save(name, label, table, floats):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER.split()+label.split())
        for key, row in sorted(table.items()):
            writer.writerow((*key, *(round(v*1e9) for v in row[:floats]), *row[floats:]))
    print(name, len(table))


if __name__ == "__main__":
    low = Invariants(1).collect()
    high = Invariants(2).collect()
    for coarse, fine in zip(low, high):
        change = max(abs(a-b) for key in fine for a, b in zip(coarse[key], fine[key]))
        print("refinement", change)
        assert change < 1e-5
    report(high[0])
    save("tests.csv", "A B deltaA deltaB energy momentum joint", high[0], 4)
    save("controls.csv", "A0 B0 charge A B driftA driftB driftQ", high[1], 8)
