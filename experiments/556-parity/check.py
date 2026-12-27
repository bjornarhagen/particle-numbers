"""Scaled detector W=v/b, including its b=0 linear-response equation."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay551.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"551-packets"/"check.py"
SPEC = spec_from_file_location("replay551", SOURCE)
fd = module_from_spec(SPEC)
SPEC.loader.exec_module(fd)


class Scaled(fd.Difference):
    def field(self, y, g):
        lap = self.laplace(y)
        density = self.b**2*fd.size2(y[1])
        vacuum = 1-fd.size2(y[0])
        lap[0] += (vacuum-g*density)*y[0]
        lap[1] += (g*vacuum-1-16*density)*y[1]
        return lap

    def true_energy(self, y, p, g):
        scale = np.array([1., self.b])[:, None]
        return self.energy(y*scale, p*scale, g)

    def outgoing(self, mode, den, shift, signal, ref):
        self.b = 1/den if den else 0.
        g = 2 if mode != 3 else 0
        y, p = fd.incident(self.x, 3, 1.)
        left, slope = fd.shape(self.x+9-shift*.25)
        right, other = fd.shape(self.x-9)
        if mode == 1:
            right *= 0
            other *= 0
        angle = .7*(signal*left+ref*right)
        y[0] = np.cos(angle)+1j*np.sin(angle)
        if mode == 2:
            other = -other
        p[0] = 1j*.7*(ref*other-signal*slope)*y[0]
        start = self.true_energy(y, p, g)
        for duration in (10, 6, 2, 2):
            self.run(y, p, g, duration)
            self.drift = max(self.drift, abs(self.true_energy(y, p, g)/start-1))
            tails = y[:, self.edge]
            tails[0] -= 1
            self.boundary = max(self.boundary, np.max(np.abs(tails)),
                                np.max(np.abs(p[:, self.edge])))
        return y, p

    def group(self, mode, den, shift):
        result = {}
        for parity in (-1, 1):
            a = self.outgoing(mode, den, shift, 1, parity)
            b = self.outgoing(mode, den, shift, -1, -parity)
            for left, right in zip(a, b):
                self.symmetry = max(self.symmetry, np.max(np.abs(left[0].conj()-right[0])),
                                    np.max(np.abs(left[1]-right[1])))
            for s, pair in ((1, a), (-1, b)):
                result[s, s*parity] = pair[0][1, ::self.sample][fd.L].copy()
        return result


def signed_profile(group):
    return fd.size2(group[1, 1])-fd.size2(group[1, -1])


def summarize(group, calibration):
    raw = []
    site, sign, threshold = calibration
    for s in (-1, 1):
        plus = group[s, 1]
        minus = group[s, -1]
        m = sqrt(.125*sum(fd.size2(plus-minus)))
        n = sqrt(.125*sum((fd.size2(plus)-fd.size2(minus))**2))
        for r in (-1, 1):
            val = fd.size2(group[s, r][site])
            f = sign*(val-threshold)
            answer = 2*int(f >= 0)-1
            raw.append((s, r, site, sign, threshold, val, f*s*r, answer, m, n))
    return raw


def reproduce(cells, rate, detail):
    scheme = Scaled(cells, rate)
    base = scheme.group(0, 16, 0)
    differences = signed_profile(base)
    location = max(range(369), key=lambda j: abs(differences[j]))
    direction = 1 if differences[location] > 0 else -1
    mid = sum(fd.size2(base[1, s][location]) for s in (-1, 1))/2
    rule = (location, direction, mid)
    rows = []
    for mode in range(4):
        for n, a in product((16, 32, 64), (-4, -1, 0, 1, 4) if mode == 0 else [0]):
            data = base if (mode, n, a) == (0, 16, 0) else scheme.group(mode, n, a)
            if (mode, n, a) == (0, 64, 0):
                weakest = signed_profile(data)
            for result in summarize(data, rule):
                if mode in (1, 3):
                    assert max(result[-2:]) < 1e-8
                rows.append((mode, n, a, *result))
        if detail:
            print("cells/unit", cells, "finished", mode, "drift", scheme.drift,
                  "edge", scheme.boundary, "sign", scheme.symmetry, flush=True)
    limit = signed_profile(scheme.group(0, 0, 0))
    parallel = signed_profile(scheme.group(2, 0, 0))
    relative = sqrt(sum((weakest-limit)**2)/sum(limit**2))
    if detail:
        print("scaled limit norm", sqrt(sum(limit**2)/8),
              "weakest profile error", relative,
              "parallel residual", sqrt(sum(parallel**2)/8))
    assert scheme.drift < 1e-5 and scheme.boundary < 1e-7 and scheme.symmetry < 1e-8
    return np.array(rows), relative


def check_cases(rows, profile):
    trials = {tuple(r[:5]): r for r in rows}
    failed = []
    for i, row in enumerate(rows[:60]):
        if abs(row[2]) <= 1 and row[9] <= .001:
            failed.append(("margin", i))
    a, b = [trials[0, n, 0, 1, 1] for n in (32, 64)]
    if abs(2*a[-2]/b[-2]-2) >= .2 or abs(4*a[-1]/b[-1]-4) >= .5:
        failed.append("scaling")
    if trials[2, 64, 0, 1, 1][-1] >= .1*b[-1]:
        failed.append("co-moving")
    if profile >= .15:
        failed.append("profile")
    return failed


def verify(detail):
    low, _ = reproduce(16, 128, detail)
    high, profile = reproduce(24, 256, detail)
    change = np.max(np.abs(high-low))
    assert change < 1e-5, change
    discrepancy = 0.
    for name, predicted in (("tests.csv", high[:60]), ("controls.csv", high[60:])):
        with (HERE/name).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == ("mode den a sigma rho site orientation threshold "
                                    "intensity margin answer field power").split()
            saved = np.array([list(map(int, r)) for r in reader], dtype=float)
        assert saved.shape == predicted.shape
        saved[:, [7, 8, 9, 11, 12]] *= 1e-7
        discrepancy = max(discrepancy, np.max(np.abs(predicted-saved)))
    assert discrepancy < 1e-5, discrepancy
    if detail:
        print("largest change", change, "largest cross difference", discrepancy)
        for shift in (-4, -1, 0, 1, 4):
            r = high[:60][high[:60, 2] == shift]
            print("offset", shift, "correct", np.sum(r[:, 10] == r[:, 3]*r[:, 4]),
                  "minimum margin", min(r[:, 9]))
    print("556 verified 60 main and 36 control rows, misses", check_cases(high, profile))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
