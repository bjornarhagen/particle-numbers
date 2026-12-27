"""Predict the receiver's effective clock and contact areas from the launch data."""

import csv
import importlib.util
from cmath import exp
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source639.py"
if not FILE.exists():
    FILE = ROOT.parent/"639-copy"/"copy.py"
SPEC = importlib.util.spec_from_file_location("radial", FILE)
SOLVER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOLVER)
OMEGA = sqrt(2)
K = 2/(1-1/32)-1/32
Y8 = (32, 37, 51, 64, 77, 91, 96)
OFFSETS = [(0, 0), (-190, 0), (190, 0), (-205, 0), (205, 0),
           (0, -4000), (0, 4000), (-190, 4000), (190, -4000)]


def predictions(x, y, z, u, v, h):
    d, f = pi/OMEGA+u, pi/OMEGA+v
    t = h/100
    a, b = OMEGA*d, OMEGA*f
    first = d-t*x*(1-cos(a))
    second = f-t*(x*(cos(a)-cos(a+b))+y*(1-cos(b)))
    mid = y*(1-OMEGA*t*x*sin(a))
    last = z*(1-OMEGA*t*(x*sin(a+b)+y*sin(b)))

    def score(d1, d2, y2, z3):
        return abs(z3+exp(1j*OMEGA*d2)*(y2+x*exp(1j*OMEGA*d1)))

    return (score(d, f, y, z), score(first, second, y, z),
            score(d, f, mid, last), score(first, second, mid, last))


def write(low, high, controls):
    table = []
    worst = (0.,)
    clocks = OFFSETS if controls else [(a, 0) for a in (-6, -3, 0, 3, 6)]
    for j, y8, s, m, (a, b) in product(
            (1, 2, 4, 8, 16, 32, 64), Y8, (-1, 0, 1) if controls else [0],
            (0, 8, 12) if controls else [0], clocks):
        key = j, y8, s, m, a, b
        h, y = j/512, y8/8
        u = (a/10000+m*h*K/100) if controls else a*y*h/100
        args = y-s, y, y/32, u, b/10000, h
        coarse, fine = low.read(*args), high.read(*args)
        for i in (1, 4, -1):
            worst = max(worst, (abs(coarse[i]-fine[i]), key, i))
        values = u, fine[1], *predictions(*args)
        table.append((*key, *(round(z*10**12) for z in values), fine[4], round(fine[-1]*10**12)))
    print("646 rows refinement balances", len(table), worst, low.error, high.error)
    assert worst[0] < 1e-7 and max(low.error, high.error) < 1e-8
    assert len(table) == (3969 if controls else 245)
    name = "controls.csv" if controls else "tests.csv"
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("j y8 s M a b u R bare time area both answer E".split())
        writer.writerows(table)


if __name__ == "__main__":
    coarse, fine = SOLVER.Solver(128), SOLVER.Solver(256)
    write(coarse, fine, False)
    write(coarse, fine, True)
