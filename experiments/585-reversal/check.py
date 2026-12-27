"""Replay shared PDE bounds, test geometry and evolve a separate grid."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import sqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SPEC = spec_from_file_location("reversal", ROOT/"reversal.py")
r = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(r)
finally:
    sys.dont_write_bytecode = old
path = ROOT/"replay582.py"
fd = r.m.load("simulation", path if path.exists() else ROOT.parent/"582-quartic"/"check.py")
SCALE = 10**12


def read(name, columns, n):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        data = [tuple(map(int, row)) for row in rows]
    assert len(data) == n and all(len(row) == len(columns.split()) for row in data)
    return data


def constants():
    assert (r.c.RATE, r.c.DEGREE, r.m.BASE) == (64, 12, 919)
    assert r.MASS == 9/8 and r.TUBE == .001
    assert 25*4e-8+1e-6+max(250/(8*16384**2), 1.2e-7)+4e-10 < .0000043/2
    assert (2.49+2e-6)/(1-9/16384) < 2.5
    assert (1+48*.25**2-r.MASS**2)/(2*r.MASS) < 2
    assert 1/(1-2/8192) < 1.001
    assert r.m.BASE*256+234 < 920*256
    assert .35*4*.2**2*2e-8+1e-9 < 5e-9


def topology(rows):
    assert len(set(x[:2] for x in rows)) == 272 and rows[0][:2] == (226, -80)
    turn, least = 0, 10**20
    for a, b in zip(rows, rows[1:]+rows[:1], strict=True):
        y, x, ep, bp, em, bm = a
        assert 226 <= y <= 234 and -80 <= x <= 48 and max(ep, em) < 249*10**8
        dy, dx = b[0]-y, b[1]-x
        assert abs(dx)+abs(dy) == 1
        assert (dy and x == -16-64*dy) or (dx and y == 230+4*dx)
        u, v = ep-em, bp-bm
        du, dv = b[2]-b[4]-u, b[3]-b[5]-v
        if u <= 0 < u+du or u+du <= 0 < u:
            if v-Q(u*dv, du) > 0:
                turn += 1 if du < 0 else -1
        t = max(0, min(1, Q(-u*du-v*dv, du*du+dv*dv))) if du or dv else 0
        least = min(least, (u+t*du)**2+(v+t*dv)**2)
    print("independent winding", turn, "clearance", sqrt(least)*1e-10, flush=True)
    assert turn != 0 and least > 43000**2


def contact(interval):
    a, b = interval
    root = int(sqrt(b*SCALE))
    while (root+1)**2 <= b*SCALE:
        root += 1
    while root**2 > b*SCALE:
        root -= 1
    h = Q(1, 65536)
    e = h*(h+Q(6, 10))
    error = (2*(root+1)+SCALE*e)*e+SCALE*h*h/4
    amount = -((-error.numerator)//error.denominator)
    return max(a-amount, 0), b+amount


def signed(a, b):
    if a[0] > b[1]:
        return a[0]-b[1]
    if b[0] > a[1]:
        return a[1]-b[0]
    return 0


def intervals(rows):
    for t, row in enumerate(rows, 920):
        assert row[0] == t and 0 < row[1] <= row[2] and 0 < row[3] <= row[4]
        a, b = row[1:3], row[3:5]
        assert row[5] == signed(a, b) and row[6] == signed(contact(a), contact(b))
    for i in (5, 6):
        print("endpoint gaps", i, rows[0][i], rows[-1][i])
        if rows[0][i] > 0 and rows[-1][i] < 0:
            before = max(a[0] for a in rows if a[i] > 0)
            after = min(a[0] for a in rows if a[0] > before and a[i] < 0)
            print("bracket", before/64, after/64, "unresolved", sum(a[i] == 0 for a in rows))


def independent(sign, rows):
    # Center of the small rectangle. First integrate to the beginning
    # of slab 919 by scaled finite differences, then step on physical fields.
    sim = fd.fd.Flux(24, 512)
    alpha = .7336-.002/32
    y, p = sim.begin((96/11, 0, 100*alpha, 66, 1, sign))
    sim.advance(y, p, 2, Q(919, 8))
    y[0] -= 1
    y[1] *= sim.b
    p[1] *= sim.b
    for _ in range(7):
        fd.rk4(sim, y, p, 2, 1/512)
    fd.rk4(sim, y, p, 2, 6/16384)
    y[0] = 0
    p[0] = 0
    fd.rk4(sim, y, p, 0, 26/16384)
    j = 1 if sign == 1 else 3
    nearest = 1.
    values = []
    for row in rows:
        if row[0] > 920:
            for _ in range(8):
                fd.rk4(sim, y, p, 0, 1/512)
        a = row[j:j+2]
        low, high = contact(a)
        x = np.sum(abs(y[1])**4)/sim.cells
        z, w = y.copy(), p.copy()
        fd.rk4(sim, z, w, 2, 1/65536)
        e, work = fd.receiver(sim, z, w, 1/65536)
        nearest = min(nearest, x-a[0]/SCALE, a[1]/SCALE-x,
                      min(e, work)-low/SCALE, high/SCALE-max(e, work))
        values.append((x, e))
    print(sign, "nearest margin of independent readings", nearest, flush=True)
    assert nearest > 0
    return np.array(values)


def verify(details):
    constants()
    rows = read("tests.csv", "theta x_tick Aplus Bplus Aminus Bminus", 272)
    controls = read("controls.csv", "tick plus_low plus_high minus_low minus_high Xgap Egap", 233)
    topology(rows)
    intervals(controls)
    plus, minus = [independent(sign, controls) for sign in (1, -1)]
    print("numerical X,E gaps at endpoints", (plus-minus)[[0, -1]], flush=True)
    main, limits = r.tables(r.trace(1, details), r.trace(-1, details))
    for data, ref, key in ((rows, main, 2), (controls, limits, 1)):
        assert all(p[:key] == q[:key] for p, q in zip(data, ref, strict=True))
        largest = np.max(abs(np.subtract(data, ref)), axis=0)
        print("maximum last-place changes", largest, flush=True)
        assert np.max(largest) <= 2
    print("585 verified", len(rows), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
