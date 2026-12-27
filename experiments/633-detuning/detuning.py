"""Stress the corrected eight-peak reader near an exact return."""

import csv
import importlib.util
from math import sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"calibration622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"calibration.py"
SPEC = importlib.util.spec_from_file_location("calibration622", PATH)
CAL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CAL)
ODE = CAL.ODE
W = sqrt(2.5)


def simulate(a, k):
    state = 2., 0., -1., 0.
    energy = CAL.energy(state, a, k)
    drift = t = last = 0.
    markers = [1+0j]
    while len(markers) < 512:
        path = ODE.coefficients(state, a, k)
        end = ODE.evaluate(*path, .25)
        if 2*state[1]+state[3] > 0 >= 2*end[1]+end[3]:
            lo, hi = 0., .25
            for _ in range(44):
                mid = (lo+hi)/2
                x, u, z, v = ODE.evaluate(*path, mid)
                if 2*u+v > 0:
                    lo = mid
                else:
                    hi = mid
            assert 5 < t+mid-last < 8
            last = t+mid
            marker = complex((x-z)/3, (v-u)/(3*W))
            if len(markers) == 456:
                clock = complex((2*x+z)/3, (2*u+v)/3)
                distance = sqrt(abs(clock-1)**2+abs(marker-1)**2)
            markers.append(marker)
        t += .25
        assert t < 4096
        state = end
        drift = max(drift, abs(CAL.energy(state, a, k)/energy-1))
    assert drift < 1e-7
    return CAL.phases(markers), distance, drift


def inverse(x, a):
    y = x
    for _ in range(14):
        y = x+a*(sin(2*y)+(9*sin(y)+sin(3*y))/8)
    return y


def measure(a, k):
    raw, distance, drift = simulate(a, k)
    fixed = [inverse(x, a) for x in raw]
    direct = CAL.reader(W, *CAL.fit(raw[:8], W))
    _, c = CAL.fit(fixed[:8], W)
    corrected = CAL.reader(W, 0., c)
    counts = [CAL.misses(read, angles, 8) for read, angles in
              [(direct, raw), (corrected, raw), (corrected, fixed)]]
    margin, radius = (0., 0.) if counts[2] else CAL.radii(fixed, W, 8, False, 0., c)
    values = raw[456], distance, c, margin, radius
    return (*counts, *(round(x*1e12) for x in values)), drift


def save(name, indices, near):
    worst = 0.
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("a6 j raw train both gap state slope margin radius".split())
        for a6 in (50, 100, 125, 500, 2000, 4500):
            a = a6/1e6
            for j in indices:
                k = .25+(1/2495236+j*a*a/100 if near else j/1e8)
                row, drift = measure(a, k)
                writer.writerow((a6, j, *row))
                worst = max(worst, drift)
                print(name, a6, j, *row, flush=True)
    print(name, "max drift", worst, flush=True)


if __name__ == "__main__":
    save("tests.csv", (-40, -34, -33, -32, -31, -30, -20, 0), True)
    save("controls.csv", (-73, -18, 5, 62), False)
