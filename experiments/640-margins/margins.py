"""Strict limiting thresholds by rational enclosure. Finite controls by 639."""

import csv
import importlib.util
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, isqrt, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source639.py"
if not FILE.exists():
    FILE = ROOT.parent/"639-copy"/"copy.py"
SPEC = importlib.util.spec_from_file_location("radial", FILE)
RADIAL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RADIAL)
SCALE = 10**12


def root(q):
    base = 10**20
    n = isqrt((base**2*q.numerator)//q.denominator)
    return Q(n, base), Q(n+1, base)


def time(x, upper):
    # epsilon = sqrt(2) asin(sqrt(x)/2).
    t = root(x)[upper]/2
    assert 0 < t < Q(1, 40)
    partial = sum(Q(comb(2*k, k), 4**k*(2*k+1))*t**(2*k+1) for k in range(7))
    return root(Q(2))[upper]*(partial+upper*t**15/(1-t*t))


def floors(bounds):
    a, b = bounds
    assert a <= b and a*SCALE//1 == b*SCALE//1
    return a*SCALE//1


@lru_cache(maxsize=None)
def design(clock, pct, code):
    eta = Q(pct, 100)

    def unchanged(gain):
        h = (1+eta)*gain
        return (Q(1, 576)-h*h)/(1+(2*clock-1)*h)

    def increase(gain):
        l = (1-eta)*gain
        return (2*l-12*l*l)/(11+(23*clock-11)*l)

    if code == 3:
        lo, hi = Q(1, 256), Q(1, 64)
        assert unchanged(lo) > increase(lo) and unchanged(hi) < increase(hi)
        for _ in range(90):
            mid = (lo+hi)/2
            if unchanged(mid) > increase(mid):
                lo = mid
            else:
                hi = mid
    else:
        lo = hi = {0: Q(1, 32), 1: Q(1, 64), 2: Q(1, 100), 4: 1/(32+16*eta)}[code]
    xmin = min(unchanged(hi), increase(lo))
    xmax = min(unchanged(lo), increase(hi))
    margin = (min(4*(1-eta)*lo, Q(1, 2)-12*(1+eta)*hi),
              min(4*(1-eta)*hi, Q(1, 2)-12*(1+eta)*lo))
    return (lo, hi), (time(xmin, 0), time(xmax, 1)), margin


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as dest:
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    tests = [(*key, *map(floors, design(*key)))
             for key in product(range(2), (0, 10, 25), range(5))]
    write("tests.csv", "clock pct code gain epsilon margin", tests)
    coarse, fine = RADIAL.Solver(128), RADIAL.Solver(256)
    controls = []
    worst = (0.,)
    for clock, code in product(range(2), (0, 3)):
        g, e, _ = design(clock, 0, code)
        gain, epsilon = float(sum(g)/2), float(sum(e)/2)
        for mode, j, offset, y, s in product(range(4), (1, 8, 64), (-101, -99, 99, 101),
                                              range(4, 13, 2), (-1, 0, 1)):
            z = gain*(y, 12, 8, sqrt(72))[mode]
            u = epsilon*offset/100
            key = clock, code, mode, j, offset, y, s
            args = y-s, y, z, u, -clock*u, j/512
            a, b = coarse.read(*args), fine.read(*args)
            for i in (0, 1, 4, 8, 9, 10):
                worst = max(worst, (abs(a[i]-b[i]), key, i))
            controls.append((*key, round(z*SCALE), round(b[1]*SCALE), b[4],
                             *[round(t*SCALE) for t in b[8:11]]))
    assert worst[0] < 1e-7 and max(coarse.error, fine.error) < 1e-8
    assert len(controls) == 2880
    print("640 refinement", worst, "balances", coarse.error, fine.error)
    write("controls.csv", "clock code mode j offset y s Z score answer source on off", controls)


if __name__ == "__main__":
    main()
