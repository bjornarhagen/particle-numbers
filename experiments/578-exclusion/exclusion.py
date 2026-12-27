"""578. Exclusion at common release by validated polynomial bounds."""

import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, isqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source569.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"569-certificate"/"certificate.py"
SPEC = spec_from_file_location("source569", SOURCE)
core = module_from_spec(SPEC)
SPEC.loader.exec_module(core)
N = core.N
CASES = [(n, a, s, t) for n in (30, 54)
         for a, s, t in [(-5, 68, 71), (0, 73, 66), (3, 66, 73)]]
BEND = 242000000


def launch(key, sign):
    n, shift, amp, ref = key
    # Sample x=-2+96j/N modulo the interval, keeping x=-2 exactly.
    hi = np.zeros((4, N))
    lo = np.zeros_like(hi)
    vel = np.zeros_like(hi)
    with localcontext() as ctx:
        ctx.prec = 85
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        root = Decimal(5).sqrt()
        for j in range(N):
            x = Decimal((96*j+46*N) % (96*N)-48*N)/N
            z, w = x+9-Decimal(shift)/8, x-9
            if min(abs(z), abs(w)) >= 8:
                continue
            left = abs(z) < 8
            arg = z if left else w
            scale = Decimal(amp if left else ref*sign)/100
            f, g = core.cos_sin(pi*arg/16)
            bump, slope = f**16, -pi*f**15*g
            c, s = core.cos_sin(scale*bump)
            turn = (-1 if left else 1)*scale*slope
            y = [c-1, s]
            v = [-s*turn, c*turn]
            if not left:
                a, b = core.cos_sin(-2*w)
                y.extend([a*bump/n, b*bump/n])
                v.extend([(2*a*slope/root+b*root*bump)/n,
                          (2*b*slope/root-a*root*bump)/n])
            for k, val in enumerate(y):
                hi[k, j] = float(val)
                lo[k, j] = float(val-Decimal.from_float(hi[k, j]))
                vel[k, j] = float(v[k])
    return hi, lo, vel


def solve(key, sign):
    n = key[0]
    assert n in (30, 54) and core.RATE == 64
    factor, offset = (60, 1e-6) if n == 30 else (200, 4e-6)
    state = launch(key, sign)
    bound = 1e-15
    prior = 1.
    records = []
    largest = 0.
    for slab in range(16*64):
        y, mass, g, defects, sizes = core.slab(state)
        x = g/64
        gain = core.UP*(1+x+x*x/(2*(1-x/3)))
        bound = gain*(bound*max(1., mass/prior)+sum(defects)/64)
        radius = core.UP*bound
        largest = max(largest, radius)
        assert radius < core.TUBE
        if slab >= 14*64:
            err = ceil(core.UP*(factor*radius+offset)*1e12)
            for k in range(8+int(slab == 1023)):
                a, b = core.detector_read(y, k/8)
                A = round(a*(n*n/900)*1e10)
                B = round(b*(n*n/900)*1e10)
                assert A*100+err < 25*10**11
                records.append((A, B, err))
        if slab < 1023:
            state, jump = core.endpoint(y, state[1], sizes)
            bound += jump
        prior = mass
    print(key, sign, "peak radius", largest,
          "max A, error", max(r[0] for r in records)*1e-10,
          max(r[2] for r in records)*1e-12, flush=True)
    assert len(records) == 1025
    return records


def separation(points):
    # Inputs are in units of 10^-10, outputs in 10^-12.
    minimum = min(a*a+b*b for a, b in points)
    for (a, b), (x, y) in zip(points, points[1:]):
        delta = (a-x)**2+(b-y)**2
        if 0 < a*(a-x)+b*(b-y) < delta:
            minimum = min(minimum, Fraction((a*y-b*x)**2, delta))
    return isqrt((minimum*10000)//1)


def save():
    tests, controls = [], []
    for key in CASES:
        plus, minus = [solve(key, s) for s in (1, -1)]
        points = []
        for i, (a, b) in enumerate(zip(plus, minus, strict=True), 14*512):
            tests.append((*key, i, *a[:2], *b[:2], a[2], b[2]))
            points.append((a[0]-b[0], a[1]-b[1]))
        d = separation(points)
        p, m = [max(r[2] for r in rows) for rows in (plus, minus)]
        lo = d-p-m-BEND
        print("lower", lo*1e-12, "predictions",
              lo > 3*10**9, max(p, m) < 10**8,
              max(r[0] for r in plus+minus) < 248*10**8, flush=True)
        controls.append((*key, d, p, m, BEND, lo))
    for file, columns, rows in [
            ("tests.csv", "tick Aplus Bplus Aminus Bminus errorplus errorminus", tests),
            ("controls.csv", "distance errorplus errorminus bend lower", controls)]:
        with (ROOT/file).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(("den a signal reference "+columns).split())
            writer.writerows(rows)
        print(file, len(rows))


if __name__ == "__main__":
    save()
