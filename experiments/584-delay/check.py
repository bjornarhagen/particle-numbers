"""Scaled carrier replay using centered differences in space and RK4."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay581.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"581-output"/"check.py"
SPEC = spec_from_file_location("replay581", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
prior = base.prior
SHORT = (0, *range(1840, 2305, 2))
QUARTERS = tuple(32*i for i in range(73, 88) if i % 4)
HALVES = tuple(128*i+64 for i in range(18, 22))


def durations():
    result = {n: (4, 8) for n in SHORT}
    for n in QUARTERS:
        result[n] = (127, 128, 129) if n in HALVES else (128,)
    return result


class Replay(base.Replay):
    def receive(self, y, p, n, sign, lengths):
        z, w = y.copy(), p.copy()
        prior.relay.vacuum(z, w)
        incoming = self.observe(z, w)[1]
        previous = 0
        for d in lengths:
            self.advance(z, w, 2, Fraction(d-previous, 8))
            previous = d
            self.monitor(z, w, 2, incoming[0])
            readings = self.observe(z, w)
            e, momentum = readings[0]
            residual = np.sum(readings, axis=0)-incoming
            residual[0] -= self.work(z)
            self.errors = np.maximum(self.errors, abs(residual))
            factor = 64/d
            score = 19*momentum+4*e
            self.costs[n, d, sign] = (e*factor**2/2, momentum*factor**4, score,
                                      -1 if score*1e6 < 1045 else 1)

    def launch(self, rate, rho, sequence):
        self.rate = rate
        amplitude, q = prior.setting()
        y, p = self.begin((96/11, 0, 100*amplitude, 66, 1, rho))
        self.run(y, p, 2, 14)
        self.partial(y, p, 2, q-14)
        self.monitor(y, p, 2, self.start)
        goal = self.start+self.work(y)-self.observe(y, p)[0, 0]
        prior.relay.vacuum(y, p)
        self.rate = 16*self.cells
        for n in (0, *range(1840, 22*128+1)):
            if n == 1840:
                self.partial(y, p, 0, 14.375-q)
            elif n:
                self.advance(y, p, 0, Fraction(1, 16))
            self.monitor(y, p, 0, goal)
            m, k = self.series(y, p)
            dot = np.vdot(prior.fd.size2(y[1])*y[1], p[1])
            slope = 4*self.b**4*dot.real/self.cells
            self.data[n, rho] = m/2, k, slope
            if n in sequence:
                self.receive(y, p, n, rho, sequence[n])

    def simulate(self, details):
        self.edge = abs(self.x) >= 42
        self.errors = np.zeros(2)
        self.far = 0.
        sequence = durations()
        rate = self.rate
        for sign in (-1, 1):
            self.launch(rate, sign, sequence)
        tests = {(n,): tuple(self.data[n, r][i] for i in range(3) for r in (1, -1))
                 for n, r in self.data if r == 1}
        controls = {(n, d): tuple(self.costs[n, d, r][i] for i in range(4) for r in (1, -1))
                    for n, ds in sequence.items() for d in ds}
        if details:
            print(self.cells, "drift", self.drift, "boundary", self.boundary,
                  "balances", self.errors, flush=True)
        assert len(tests) == 978 and len(controls) == 488
        assert self.drift < 1e-5 and self.boundary < 1e-7 and max(self.errors) < 1e-8
        return tests, controls


def compare(name, columns, keys, coarse, fine, details):
    refinement = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        for key, row in zip(sorted(fine), reader, strict=True):
            assert tuple(map(int, row[:keys])) == key
            values = tuple(map(int, row[keys:]))
            for i in (0, 2):
                assert ((coarse[key][i] >= coarse[key][i+1]) ==
                        (fine[key][i] >= fine[key][i+1]) ==
                        (values[i] >= values[i+1])), key
            for j, (a, b, raw) in enumerate(zip(coarse[key], fine[key], values, strict=True)):
                if j >= 6:
                    assert a == b == raw
                else:
                    refinement = max(refinement, abs(a-b))
                    cross = max(cross, abs(b-raw*1e-14))
    if details:
        print(name, "refinement", refinement, "cross", cross)
    assert max(refinement, cross) < 1e-8


def analyze(tests, controls):
    def brackets(table):
        out = []
        for i in (0, 2):
            sign = [row[i] >= row[i+1] for _, row in sorted(table.items())]
            out.append([k for k, a, b in zip(sorted(table), sign, sign[1:]) if a != b])
        return out

    print("free crossing left indices", brackets(tests))
    for d in (4, 8):
        selected = {n: row for (n, h), row in controls.items() if h == d}
        print("d", d, "left indices", brackets(selected))
        for j in (0, d):
            errors = np.array([np.subtract(row[:4], tests[n+j,][:4]).reshape(2, 2)
                               for n, row in selected.items() if n])
            print("shift", j, "max", np.max(abs(errors), axis=(0, 2)),
                  "gaps", np.max(abs(np.diff(errors, axis=2)), axis=(0, 2)))
    for d in (127, 128, 129):
        signs = np.array([v[-2:] for (_, k), v in controls.items() if k == d])
        print("d", d, "correct", np.sum(signs == [1, -1]), "of", signs.size)


def verify(details):
    low, first = Replay(16, 192).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "n Xplus Xminus Kplus Kminus dXplus dXminus",
            1, low, high, details)
    compare("controls.csv", "n d Aplus Aminus Bplus Bminus Splus Sminus answerplus answerminus",
            2, first, second, details)
    if details:
        analyze(high, second)
    print("584 verified 978 free pairs and 488 paired contact schedules")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
