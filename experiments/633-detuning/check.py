"""Modal replay, independent circular scans and perturbation witnesses."""

import argparse
import csv
import importlib.util
from cmath import exp, phase
from fractions import Fraction as Q
from math import cos, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"check622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"check.py"
SPEC = importlib.util.spec_from_file_location("check622", PATH)
CHECK = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECK)
W = CHECK.W


def inverse(z, a):
    lo, hi = -4., 4.
    p = phase(z)
    for _ in range(55):
        x = (lo+hi)/2
        c = cos(x)
        if x-a*sin(x)*(1+2*c+c*c/2) > p:
            hi = x
        else:
            lo = x
    return exp(1j*x)


def classify(samples, fit):
    # Use all other directions to detect nearly tied scores.
    table = [exp(-1j*(tau*W*i+i*fit[1])) for i in range(512)]
    near = 10.
    failed = 0
    for n in range(8, 512):
        z = samples[n]
        truth = abs(phase(z*table[n]))
        rival = min(abs(phase(z*t)) for j, t in enumerate(table) if n != j)
        near = min(near, abs(truth-rival))
        failed += truth >= rival
    return failed, near


def separation(z, a, k):
    # At a maximum X' is zero. Recover the positive branch of X by energy.
    level = CHECK.ODE.energy(1., 1., 0., 0., a, k)

    def difference(x):
        return CHECK.ODE.energy(x, z.real, 0., -z.imag*W, a, k)-level

    lo, hi = .25, 2.75
    assert difference(lo) < 0 < difference(hi)
    for _ in range(60):
        x = (lo+hi)/2
        if difference(x) > 0:
            hi = x
        else:
            lo = x
    return sqrt((x-1)**2+abs(z-1)**2)


def verify(name, indices, near, details):
    with (ROOT/name).open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == "a6 j raw train both gap state slope margin radius".split()
        rows = [tuple(map(int, row)) for row in data]
    assert [row[:2] for row in rows] == [(a6, j) for a6 in (50, 100, 125, 500, 2000, 4500)
                                        for j in indices]
    closest = 10.
    worst = error = 0.
    for row in rows:
        a6, j = row[:2]
        amp = Q(a6, 10**6)
        a = float(amp)
        k = float(Q(311905, 1247618)+j*amp**2/100 if near else Q(25000000+j, 10**8))
        _, raw, _, drift, _ = CHECK.trace(a, k, W)
        worst = max(worst, drift)
        fixed = [inverse(z, a) for z in raw]
        plain = CHECK.estimate(raw[:8], W)
        corrected = CHECK.estimate(fixed[:8], W)
        verdicts = [classify(raw, plain), classify(raw, corrected), classify(fixed, corrected)]
        counts, gaps = zip(*verdicts)
        closest = min(closest, *gaps)
        if details or min(gaps) < 1e-9:
            print(name, a6, j, "misses", counts, "closest score gaps", gaps, flush=True)
        assert counts == row[2:5], (row, counts)
        if counts[2]:
            margin = radius = 0.
        else:
            margin, radius = CHECK.tolerance(fixed, W, 8, False, corrected)
            # Check the late-only radius independently from the two adjacent labels.
            ordered = sorted(((j*(W*tau+corrected[1])) % tau, j) for j in range(512))
            gaps = []
            for n, (u, lbl) in enumerate(ordered):
                if lbl < 8:
                    continue
                shift = phase(fixed[lbl]*exp(-1j*u))
                gaps += [((u-ordered[n-1][0]) % tau)/2+shift,
                         ((ordered[(n+1) % 512][0]-u) % tau)/2-shift]
            assert abs(min(gaps)-margin) < 1e-10
        fields = phase(raw[456]), separation(raw[456], a, k), corrected[1], margin, radius
        error = max(error, *(abs(x-y*1e-12) for x, y in zip(fields, row[5:], strict=True)))
    print(name, "drift", worst, "maximum gap", error, "closest score gap", closest)
    assert error < 1e-7 and closest > 0.


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    verify("tests.csv", (-40, -34, -33, -32, -31, -30, -20, 0), True, args.details)
    verify("controls.csv", (-73, -18, 5, 62), False, args.details)
    print("633 verified 48 near-return and 24 control trajectories")
