"""Closed-form probabilities and Fourier checks. No state vectors or gates."""

import argparse
import csv
from math import cos, floor, hypot, pi, sin
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HEAD = ["case", "k", "j", "port", "purity", "joint", "d", "e"]
HEAD += [b+str(p)+str(r) for b in "xzw" for p in range(2) for r in range(2)]


def probabilities(case, k, j):
    t, f = pi*k/16, pi*j/8
    c, s = cos(t), sin(t)
    v = 1. if case in (1, 4) else c
    phase = f+t if case == 4 else f
    p = (1+v*cos(phase))/2
    ports = [p, 1-p]
    purity = 1-((1-v)*(1+v))/2
    joint = .5 if case == 3 else 1.
    d = s if case == 0 else 0.
    e = s if case == 2 else 0.
    if case in (0, 1, 2, 4):
        assert abs(d*d+e*e+v*v-1) < 1e-12

    flat = [x/2 for x in ports for _ in (0, 1)]
    blank = [p, 0., 1-p, 0.]
    # Detector result r has weight cos²(t/2) or sin²(t/2).
    # The port phase shifts by pi for the second result.
    erase = [((1+(-1)**r*c)/2)*((1+(-1)**(r+b)*cos(f))/2)
             for b in range(2) for r in range(2)]
    z = erase if case == 0 else (flat if case == 3 else blank)
    w = erase if case == 2 else blank
    for group in (flat, z, w):
        for b in (0, 1):
            assert abs(sum(group[2*b:2*b+2])-ports[b]) < 1e-12
    return [p, purity, joint, d, e]+flat+z+w


def harmonic(samples):
    x = sum(a*cos(pi*j/8) for j, a in enumerate(samples))/8
    y = sum(a*sin(pi*j/8) for j, a in enumerate(samples))/8
    return hypot(x, y)


def check_curve(case, k, scan):
    expected = 1 if case in (1, 4) else cos(pi*k/16)
    assert abs(2*harmonic([r[0] for r in scan])-expected) < 1e-12
    empty = 0
    for start in (5, 9, 13):
        for detector in range(2):
            column = start+detector
            group = [r[column] for r in scan]
            masses = [r[column]+r[column+2] for r in scan]
            assert max(masses)-min(masses) < 1e-12
            if not any(masses):
                assert not any(group)
                empty += 1
                continue
            visibility = 2*harmonic(group)/masses[0]
            recovered = (case, start) in ((0, 9), (2, 13))
            assert abs(visibility-(1 if recovered else expected)) < 1e-12
    return empty


def verify(details):
    maximum, empty = 0, 0
    for filename, cases in (("tests.csv", [0]), ("controls.csv", [1, 2, 3, 4])):
        with (ROOT/filename).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == HEAD
            rows = [list(map(int, fields)) for fields in reader]
        assert len(rows) == 144*len(cases)
        for i, case in enumerate(cases):
            for k in range(9):
                scan = [probabilities(case, k, j) for j in range(16)]
                empty += check_curve(case, k, scan)
                for j, theoretical in enumerate(scan):
                    row = rows[(9*i+k)*16+j]
                    assert row[:3] == [case, k, j]
                    assert len(row) == len(HEAD) == 3+len(theoretical)
                    for col, actual, value in zip(HEAD[3:], row[3:], theoretical):
                        error = abs(actual-floor(value*10**12+.5))
                        assert error <= 1, (case, k, j, col, actual, value)
                        assert 0 <= actual <= 10**12
                        maximum = max(maximum, error)
        if details:
            print(filename, len(rows), "rows verified")
    if details:
        print("maximum last-place difference", maximum, "empty condition groups", empty)
    print("544 verified 720 rows, unread ports and all joint probabilities")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
