"""Check rounded tolerances against worst scores and replay nonlinear contacts."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay639.py"
if not FILE.exists():
    FILE = ROOT.parent/"639-copy"/"check.py"
SPEC = importlib.util.spec_from_file_location("intensity", FILE)
INTENSITY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(INTENSITY)
S = 10**12


def x_bounds(e):
    # Alternating series for 2-2cos(sqrt(2)*e).
    assert 0 < e < F(35, 1000)
    t = 2*e**2
    lower = 2*sum((-1)**(k+1)*t**k/math.factorial(2*k) for k in range(1, 7))
    return lower, lower+2*t**7/math.factorial(14)


def radial_limit(clock, s, z):
    # D(x) = squared score minus upper threshold squared at Y=12.
    # Evaluate intercept and slope from the two worst-phase expressions.
    def difference(x):
        co = 1-x/2
        real = z*z+s*s-2*s*z*(co if clock else 1)
        inner = 12*x/2+z*((1-co) if clock else -x/2)
        return real+2*(12-s)*inner-(1 if s else F(1, 4))

    intercept = difference(F(0))
    slope = difference(F(1))-intercept
    assert intercept < 0 < slope
    assert difference(F(1, 800)) == intercept+slope/800
    return -intercept/slope


def check_limit(clock, pct, code, gain, epsilon, margin):
    low, high = F(100-pct, 100), F(100+pct, 100)
    left, right = F(gain, S), F(gain+1, S)

    def bounds(g):
        return radial_limit(clock, 0, 12*high*g), radial_limit(clock, 1, 12*low*g)

    if code == 3:
        def increasing(g):
            a, b = bounds(g)
            return a > b

        assert increasing(left) and not increasing(right)
        for _ in range(48):
            candidate = (left+right)/2
            if increasing(candidate):
                left = candidate
            else:
                right = candidate
    else:
        g = {0: F(1, 32), 1: F(1, 64), 2: F(1, 100),
             4: F(1, 2)/(4*low+12*high)}[code]
        assert left <= g < right
        left = right = g
    plus, zero = bounds(left)[1], bounds(right)[0]
    assert x_bounds(F(epsilon, S))[1] < min(plus, zero)
    assert x_bounds(F(epsilon+1, S))[0] > min(bounds(right)[1], bounds(left)[0])
    assert F(margin, S) <= min(4*left*low, F(1, 2)-12*right*high)
    assert min(4*right*low, F(1, 2)-12*left*high) < F(margin+1, S)
    center = (left+right)/2
    return float(center), math.sqrt(2)*math.asin(math.sqrt(min(bounds(center)))/2)


def verify(details):
    settings = {}
    with (ROOT/"tests.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "clock pct code gain epsilon margin".split()
        keys = product([0, 1], [0, 10, 25], range(5))
        for key, row in zip(keys, table, strict=True):
            raw = tuple(map(int, row))
            assert raw[:3] == key
            settings[key] = check_limit(*raw)
    grids = INTENSITY.Audit(8), INTENSITY.Audit(16)
    count = 0
    refine = cross = 0.
    closest = (math.inf,)
    misses = Counter()
    with (ROOT/"controls.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "clock code mode j offset y s Z score answer source on off".split()
        keys = product([0, 1], [0, 3], [0, 1, 2, 3], [1, 8, 64], [-101, -99, 99, 101],
                       [4, 6, 8, 10, 12], [-1, 0, 1])
        for key, row in zip(keys, table, strict=True):
            raw = tuple(map(int, row))
            assert len(raw) == 13 and raw[:7] == key
            clock, code, mode, j, p, y, s = key
            gain, threshold = settings[clock, 0, code]
            u = (p/100)*threshold
            v = -u if clock else 0.
            levels = [4, 6, 8, 10, 12]
            z = gain*[y, max(levels), sum(levels)/5,
                      math.sqrt(sum(k*k for k in levels)/5)][mode]
            a, b = (solver.observation(j/512, u, v, y-s, y, z) for solver in grids)
            assert a[4] == b[4] == raw[9]
            for i, column in [(0, 7), (1, 8), (8, 10), (9, 11), (10, 12)]:
                refine = max(refine, abs(a[i]-b[i]))
                cross = max(cross, abs(raw[column]/S-b[i]))
            closest = min(closest, (min(abs(b[1]-x) for x in (.5, 1)), key))
            misses[clock, code, mode, j, abs(p)] += b[4] != s
            count += 1
    if details:
        print("refinement cross closest", refine, cross, closest)
        print("misses per 30", sorted(misses.items()))
    for solver in grids:
        if details:
            print("rate energy angular", solver.rate, solver.energy, solver.angular)
        assert max(solver.energy, solver.angular) < 1e-8
    assert refine < 1e-7 and cross < 1e-7
    assert count == 2880 and len(settings) == 30
    print("640 verified 30 limiting bounds and 2880 finite comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
