"""Recompute the shifted detector in a phase frame tied to the top mode."""
import argparse
import csv
from fractions import Fraction as F
from math import cos, sin, log, sqrt, pi, fsum, hypot
from pathlib import Path

BASE = Path(__file__).resolve().parent
TOL = 2e-11


def readings(m, x, indices):
    coeff = []
    for k in range(m, 0, -1):
        shift = 0.0
        for _ in range(14):
            shift = (k*k-shift)**2/(2*m**4)
        if k == m:
            top = shift
        angle = pi*(shift-top+2*float((k-m)*x % 1))
        amp = sin(pi*shift)/pi
        coeff.append((shift, k*k, amp*cos(angle), amp*sin(angle)))
    for n in indices:
        a = fsum(u/(d+(n-k)) for d, k, u, v in coeff)
        b = fsum(v/(d+(n-k)) for d, k, u, v in coeff)
        yield hypot(a, b)


def check_row(m, x, row, details):
    end = m*m
    sweep = m <= 128
    indices = range(1 if sweep else end-1, end+1)
    values = dict(zip(indices, readings(m, x, indices)))
    truth = {k*k for k in range(1, m+1)}
    wrong = []
    margins = {}
    for n, v in values.items():
        d = v-2/pi
        assert abs(d) > TOL
        margins[n] = d if n in truth else -d
        if (d > 0) != (n in truth):
            wrong.append(n)
    assert int(row["inputs"]) == len(values)
    assert len(wrong) == int(row["wrong"])
    assert row["first_wrong"] == str(min(wrong, default=""))

    if sweep:
        assert abs(float(row["other_margin"])-min(margins[n] for n in range(1, end-1))) < TOL
    else:
        assert row["other_margin"] == ""
    g = []
    for n, field in ((end, "square"), (end-1, "neighbor")):
        assert abs(float(row[field])-values[n]) < TOL
        assert abs(float(row["G_"+field])/(2*pi*m)-margins[n]) < TOL
        g.append(margins[n]*(2*pi*m))

    if not details:
        return
    if sweep:
        if x == 0 or x == F(1, 8):
            estimate = log(m) if x == 0 else -log(2*sin(pi/8))
            print(m, x, "errors against leading term", [round(v-estimate, 6) for v in g])
        if wrong:
            print(m, x, "wrong inputs", wrong)
    else:
        v = abs(x+F(1, m))*m-F(m, 6)
        term = 15/4-pi*sqrt(3)*float(v)
        errors = [m*score-term-sign*pi*pi/144 for score, sign in zip(g, (1, -1))]
        print(m, "side", 1 if x > 0 else -1, "v", v, "wrong", wrong, "MG errors",
              [round(e, 7) for e in errors])


def verify(details):
    expected = {(m, F(k, 24)) for m in (8, 16, 32, 64, 128)
                for k in (-6, -4, -3, 0, 3, 4, 6)}
    expected.update((m, s*(F(1, 6)+F(v, 100*m))-F(1, m))
                    for m in (256, 1024, 4096) for v in (0, 65, 69, 72) for s in (-1, 1))
    assert len(expected) == 59

    with (BASE/"offsets.csv").open(newline="") as f:
        data = csv.DictReader(f)
        assert data.fieldnames == ("M x inputs wrong first_wrong other_margin square "
                                    "neighbor G_square G_neighbor").split()
        for row in data:
            m, x = int(row["M"]), F(row["x"])
            expected.remove((m, x))
            check_row(m, x, row, details)
    assert not expected
    print("303 checked 35 full sweeps and 24 near-edge tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
