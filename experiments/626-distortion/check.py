"""Check with forced oscillator responses, phase bisection and modal trajectories."""

import argparse
import csv
import importlib.util
from cmath import exp, phase
from math import cos, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"check622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"check.py"
SPEC = importlib.util.spec_from_file_location("check622", PATH)
CHECK = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECK)
W = sqrt(2.5)


def variation(n):
    # Response from rest of each linear oscillator to the quadratic forcing.
    t = tau*n

    def response(natural, spectrum):
        x = v = 0.
        for source, amplitude in spectrum:
            scale = amplitude/(natural**2-source**2)
            x += scale*(cos(source*t)-cos(natural*t))
            v += scale*(natural*sin(natural*t)-source*sin(source*t))
        return x, v

    _, delay = response(1, [(0, -3.75), (2, -.75), (2*W, -3)])
    x, v = response(W, [(0, 1.875), (2*W, 1.875), (W+1, -3), (W-1, -3)])
    return ((x-1j*v/W)*exp(-1j*t*W)).imag+W*delay


def adjusted(z, a):
    u = phase(z)
    lo, hi = u-.1, u+.1
    for _ in range(45):
        t = (lo+hi)/2
        v = cos(t)
        prediction = t-a*sin(t)*(1+2*v+v*v/2)
        if prediction < u:
            lo = t
        else:
            hi = t
    return exp(1j*t)


def challenge(markers, a):
    direct = [adjusted(z, a) for z in markers]
    opposite = [adjusted(z, -a) for z in markers]
    perturb = [z*exp(.0001j) for z in markers[:8]]
    for index in (1, 2, 4, 7, 0):
        def failures(training, samples):
            if index:
                ratio = training[index]*exp(-tau*1j*W*index)
                fit = 0., phase(ratio)/index
            else:
                fit = CHECK.estimate(training[:8], W)
            guesses = CHECK.classify(samples, W, fit, 8)
            return sum(x != j for j, x in enumerate(guesses, 8))
        yield (index, failures(markers, markers), failures(perturb, markers),
               failures(direct, markers), failures(direct, direct),
               failures(opposite, opposite))


def read(name, header):
    with (ROOT/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        return [tuple(map(int, row)) for row in table]


def verify(details):
    tests = read("tests.csv", "a6 dk7 l raw bias train both reverse")
    paired = read("controls.csv", "a6 n predicted measured even")
    assert len(paired) == 64 and len(tests) == 150
    row = index = 0
    worst = gap = 0.
    for a6 in (25, 100, 300, 1000, 3000):
        a = a6*1e-6
        for dk in (-10, -2, 0, 2, 4, 10):
            _, markers, _, drift, _ = CHECK.trace(a, .25+dk*1e-7, W)
            worst = max(worst, drift)
            for calculated in challenge(markers, a):
                assert (a6, dk, *calculated) == tests[row], (tests[row], calculated)
                row += 1
            if details:
                print("Case", a6, dk, "peak 7", tests[row-2], "drift", drift, flush=True)
            if dk == 0 and a6 in (300, 1000):
                _, negative, _, drift, _ = CHECK.trace(-a, .25, W)
                worst = max(worst, drift)
                for n in range(1, 33):
                    predicted = variation(n)
                    difference = phase(markers[n]/negative[n])/(2*a)
                    even = phase(markers[n]*negative[n]*exp(-2j*tau*W*n))/(2*a*a)
                    data = paired[index]
                    assert data[:2] == (a6, n)
                    index += 1
                    check = predicted, difference, even
                    gap = max(gap, *(abs(x-y/1e8) for x, y in zip(check, data[2:], strict=True)))
    assert gap < 1e-4
    print("626 verified 150 tests and 64 controls, relative drift", worst, "gap", gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
