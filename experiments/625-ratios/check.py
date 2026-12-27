"""Order the linear points around the circle, then integrate the nonlinear modes."""

import argparse
import csv
import importlib.util
from cmath import exp, phase
from fractions import Fraction as Q
from math import pi, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"check622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"check.py"
SPEC = importlib.util.spec_from_file_location("check622", PATH)
CHECK = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECK)
UNIT = 10**30


def approximate(code):
    # Integer lower approximations. Error <1 except that rationals are exact.
    if code < 4:
        a, b, c = [(2, 0, -5), (1, -1, -1), (1, 0, -2), (1, 0, -3)][code]
        left, right = UNIT, 2*UNIT
        while right-left > 1:
            x = (left+right)//2
            if a*x*x+b*x*UNIT+c*UNIT**2 < 0:
                left = x
            else:
                right = x
        return left, 1
    if code == 4:
        def estimate(n):
            return 2*UNIT*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                              for d in (2, 3) for j in range(n))
        lo, hi = estimate(60), estimate(61)
        assert lo < hi and int(lo) == int(hi)
        return int(lo), 1
    return [829, 809, 832][code-5]*UNIT//512, 0


def spacing(code, n):
    rate, unit_error = approximate(code)
    points = sorted(((j*rate) % UNIT, j) for j in range(n))
    # Irrational point order is stable if all adjacent gaps exceed the error.
    candidates = set()
    for j, (x, i) in enumerate(points):
        y, h = points[j-1]
        d = abs(i-h)
        length = x-y+(UNIT if j == 0 else 0)
        assert not unit_error or length > d*unit_error
        candidates.add((length, d))
    best, lag = min(candidates)
    assert all(d == lag or gap-best > unit_error*(lag+d) or
               (not unit_error and gap == best and d > lag)
               for gap, d in candidates)
    closest = (lag*rate+UNIT//2)//UNIT
    assert abs(lag*rate-closest*UNIT) == best
    delta = lag*unit_error
    reduction = UNIT//10**15
    return lag, closest, (best-delta)//reduction, (best+delta+reduction-1)//reduction


def read(name, header):
    with (ROOT/name).open(newline="") as stream:
        incoming = csv.reader(stream)
        assert next(incoming) == header.split()
        return [tuple(map(int, row)) for row in incoming]


def gap(angles, rate):
    # Inspect the two adjacent labels in the fixed design.
    order = sorted(((tau*rate*i) % tau, i) for i in range(512))
    margin = pi
    for n, (center, label) in enumerate(order):
        shift = phase(angles[label]*exp(-1j*center))
        left = (center-order[n-1][0]) % tau
        right = (order[(n+1) % 512][0]-center) % tau
        margin = min(margin, left/2+shift, right/2-shift)
    assert margin > 0
    return margin


def verify(details):
    linear = read("tests.csv", "id N d p low high")
    checks = read("controls.csv", "id h M amplitude energy time misses angle absolute")
    assert [row[:2] for row in linear] == [(code, 2**b) for code in range(8)
                                           for b in range(2, 17)]
    for code, n, *data in linear:
        assert tuple(data) == spacing(code, n), (code, n, data)
    assert [row[:3] for row in checks] == [(j, h, m) for j in range(8)
                                            for h in (-4, 0, 4) for m in (0, 8, 32)]
    maximum = change = 0.
    for code, rate in enumerate((sqrt(2.5), (1+sqrt(5))/2, sqrt(2), sqrt(3), pi/2,
                                829/512, 809/512, 13/8)):
        base = (1-3/(1+2*rate**2))/2
        a = 1e-4
        for _ in range(12):
            a = sqrt(9e-8/(9+(15-12*base)*a+(8.25-12*base)*a*a))
        assert abs(CHECK.ODE.energy(1., 1., 0., 0., a, base)*a*a-9e-8) < 1e-20
        for j, h in enumerate((-4, 0, 4)):
            k = (1-3/(1+2*(rate+h*1e-6)**2))/2
            energy = CHECK.ODE.energy(1., 1., 0., 0., a, k)*a*a
            times, marks, _, drift, _ = CHECK.trace(a, k, sqrt(2*(1+base)))
            maximum = max(maximum, drift)
            for entry in checks[9*code+3*j:9*code+3*j+3]:
                _, _, m, amp, en, time, misses, angle, absolute = entry
                assert abs(a-amp/1e12) < 1e-12 and abs(energy-en/1e15) < 1e-15
                assert abs(times[-1]-time/1e6) < 2e-6
                fit = CHECK.estimate(marks[:m], rate) if m else (0., 0.)
                labels = CHECK.classify(marks, rate, fit, m)
                errors = sum(t != v for t, v in enumerate(labels, m))
                if code == 7 and m == 0:
                    assert all((n*13) % 8 == ((n+8)*13) % 8 for n in range(504))
                    errors = 512
                assert misses == errors, (entry, errors)
                radius = 0.
                if errors == 0:
                    radius = (CHECK.tolerance(marks, rate, m, False, fit)[1] if m
                              else gap(marks, rate))
                cost = min(abs(z)*a*sin(radius) for z in marks)
                assert abs(cost-absolute/1e15) < 1e-11
                change = max(change, abs(radius-angle/1e12))
                if details:
                    print(code, h, m, "misses", errors, "angular", radius, "physical", cost,
                          flush=True)
    assert change < 1e-7
    print("625 verified 120 gaps and 72 controls, drift", maximum, "angular gap", change)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
