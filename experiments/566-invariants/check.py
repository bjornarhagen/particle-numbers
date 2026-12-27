"""Independent scaled evolution, discrete field energies and exchange balances."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay565.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"565-release"/"check.py"
SPEC = spec_from_file_location("replay565", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
fd = prior.fd


class Flux(prior.Replay):
    def values(self, y, p):
        # Centered derivative of order 12. Gradient energy uses the
        # independent Laplacian quadratic form, including its null mode.
        derivative = np.zeros_like(y)
        for j in range(1, 7):
            coeff = ((-1)**(j+1)*factorial(6)**2*self.cells /
                     (j*factorial(6-j)*factorial(6+j)))
            derivative += coeff*(np.roll(y, -j, axis=1)-np.roll(y, j, axis=1))
        field = y.copy()
        field[0] -= 1
        kinetic = .5*(fd.size2(p)-(field.conj()*self.laplace(field)).real)
        momentum = -(p.conj()*derivative).real
        s, probe = fd.size2(y)
        density = kinetic[1]+probe/2+4*self.b**2*probe**2
        detector = np.array([np.sum(density), np.sum(momentum[1]),
                             np.sum((y[1].conj()*p[1]).imag)])/self.cells
        signal = np.array([np.sum(kinetic[0]+.25*(s-1)**2),
                           np.sum(momentum[0])])/(self.cells*self.b**2)
        # Coupled interaction energy divided by b².
        signal[0] += np.sum((s-1)*probe)/self.cells
        return detector, signal

    def capture(self, key, table, controls):
        y, p = self.begin((*key[:4], 1, key[4]))
        initial, source = self.values(y, p)
        assert initial[2] < 0
        assert abs(initial[2]+np.sqrt(5)*np.sum(fd.size2(y[1]))/self.cells) < 1e-12
        ref = initial[:2]/abs(initial[2])
        previous = 0
        for q in (0, 12, 14, 16, 18, 20):
            self.run(y, p, 2, q-previous)
            previous = q
            self.sample_state(y, p, 2)
            branch, other = self.values(y, p)
            delta = abs(branch[:2]-initial[:2]+other-source)/abs(initial[2])
            self.exchange = np.maximum(self.exchange, delta)
            self.charge = max(self.charge, abs(branch[2]/initial[2]-1))
            start = branch[:2]/abs(branch[2])
            self.switch(y, p)
            z, w = y.copy(), p.copy()
            differences = []
            for _ in range(4):
                self.run(z, w, 0, 1)
                self.sample_state(z, w, 0)
                result, _ = self.values(z, w)
                value = result[:2]/abs(result[2])
                differences.append([*(value-start), (result[2]-branch[2])/branch[2]])
            drift = np.max(np.abs(differences), axis=0)
            self.after = np.maximum(self.after, drift)
            controls[key+(q,)] = (*ref, initial[2]*self.b**2, *start, *drift)
            if q > 0:
                table[key+(q,)] = (*value, *(value-ref))
            else:
                self.blank.setdefault(key[0], value)
                assert np.max(abs(self.blank[key[0]]-value)) < 1e-10


def simulate(cells, rate, details):
    method = Flux(cells, rate)
    method.blank = {}
    method.exchange = np.zeros(2)
    method.after = np.zeros(3)
    method.charge = 0.
    table, controls = {}, {}
    for n in (30, 54):
        for a, first in ((-5, 68), (0, 73), (3, 66)):
            for r in (1, -1):
                method.capture((n, a, first, 139-first, r), table, controls)
    if details:
        print(cells, "total drift", method.drift, "edge", method.boundary,
              "exchange", method.exchange, "charge", method.charge,
              "free drifts", method.after, flush=True)
    assert method.boundary < 1e-7
    assert max(method.drift, method.charge, *method.exchange, *method.after) < 1e-5
    assert len(table) == 60 and len(controls) == 72

    plus, minus = [np.asarray(table[30, -5, 68, 71, s, 16][:2]) for s in (1, -1)]
    direction = plus-minus
    center = (plus+minus)*.5
    classified = {}
    for key, values in table.items():
        projections = direction*(values[:2]-center)
        answers = [1 if score >= 0 else -1 for score in (*projections, sum(projections))]
        classified[key] = (*values, *answers)
    return classified, controls


def compare(name, data, count, low, high, details):
    header = "den a signal reference rho q "+data
    change = cross = 0.
    with (HERE/name).open(newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        for key, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:6])) == key
            for j, (x, y, z) in enumerate(zip(low[key], high[key], row[6:], strict=True)):
                change = max(change, abs(x-y))
                cross = max(cross, abs(y-int(z)/(1e9 if j < count else 1)))
    if details:
        print(name, "refinement", change, "cross", cross)
    assert max(change, cross) < 1e-5, (name, change, cross)


def verify(details):
    low, first = simulate(16, 128, details)
    high, second = simulate(24, 256, details)
    compare("tests.csv", "A B deltaA deltaB energy momentum joint", 4, low, high, details)
    compare("controls.csv", "A0 B0 charge A B driftA driftB driftQ", 8, first, second, details)
    if details:
        for q in (12, 14, 16, 18, 20):
            group = [(k[4], v) for k, v in high.items() if k[5] == q
                     and not (q == 16 and k[:2] == (30, -5))]
            print(q, "correct",
                  [sum(v[j] == label for label, v in group) for j in (-3, -2, -1)],
                  "of", len(group))
        positive, negative = [np.array([v[:2] for k, v in high.items() if k[4] == r])
                              for r in (1, -1)]
        gaps = np.sqrt(np.sum((positive[:, None]-negative[None, :])**2, axis=-1))
        print("nearest opposite products", np.min(gaps))
    print("566 verified 60 invariant readouts and 72 conservation rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
