"""Continuous enclosures of the free quartic slope, including release spread."""

import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, floor
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source585.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"585-reversal"/"reversal.py"
SPEC = spec_from_file_location("reversal", SOURCE)
r = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(r)
finally:
    sys.dont_write_bytecode = old

FIRST, LAST = 960, 1000
SCALE = 10**12
H = Q(1, 65536)
HEADER = "tick plus_low plus_high minus_low minus_high"
EXTRA = " delta_low delta_high XE EY"


def differentiated(y):
    # Evaluate every coefficient of integral (v dot v)^2 on the spatial grid.
    intensity = np.zeros((25, r.m.N))
    for i in range(13):
        for j in range(13):
            intensity[i+j] += y[i, 0]*y[j, 0]+y[i, 1]*y[j, 1]
    products = intensity@intensity.T
    quartic = np.zeros(49)
    for i, row in enumerate(products):
        quartic[i:i+25] += row
    return (64*r.c.DX)*np.arange(1, 49)*quartic[1:]


def interval(poly, start, end, allowance):
    def terms(z):
        powers = np.full(48, z, dtype=float)
        powers[0] = 1.
        return np.cumprod(powers)*poly
    a, b = terms(start), terms(end)
    low = np.minimum(a, b).sum()-allowance
    high = np.maximum(a, b).sum()+allowance
    return floor(low*SCALE), ceil(high*SCALE)


def trace(sign, details, probe=None):
    _, cells, initial = r.initial(sign, details)
    result = [[] for _ in range(LAST-FIRST)]
    stats = np.zeros(4)
    for j, k, state in cells:
        phase = 1-j/256
        radius = initial
        for tick in range(r.FIRST, LAST+1):
            y, growth, defect, norms, _ = r.free_slab(state)
            assert 0 < growth < .13
            x = growth/64
            radius = r.UP*(radius+defect/64)*(1+x+x*x/(2*(1-x/3)))
            assert radius < r.TUBE
            if tick >= FIRST:
                polynomial = differentiated(y)
                if probe is not None:
                    probe(y, polynomial, phase)
                width = r.UP*(.085*radius+3.5e-7)
                # Absolute interval [k/64,(k+1)/64] spans two free steps.
                if tick < LAST:
                    result[tick-FIRST].append(interval(polynomial, phase, 1., width))
                if tick > FIRST:
                    result[tick-FIRST-1].append(interval(polynomial, 0., phase, width))
                stats = np.maximum(stats, (growth, defect, radius, width))
            if tick < LAST:
                state, jump = r.c.endpoint(y, state[1], norms)
                radius += jump
        if details:
            print(sign, j, k, "end radius", radius, flush=True)
    assert all(len(box) == 32 for box in result)
    print(sign, "growth defect radius slope allowance", stats, flush=True)
    return [(min(x for x, y in box), max(y for x, y in box)) for box in result]


def tables(plus, minus):
    samples, controls = [], []
    pad = ceil(Q(22, 100)*H*SCALE)
    for tick, (p, m) in enumerate(zip(plus, minus, strict=True), FIRST):
        samples.append((tick, *p, *m))
        a, b, c, d = p[0]-pad, p[1]+pad, m[0]-pad, m[1]+pad
        xe = floor(Q(m[0]-p[1], 2)-H*SCALE/5)
        ey = floor(Q(m[0]-p[1], 6)-H*SCALE/20)
        controls.append((tick, a, b, c, d, a-d, b-c, xe, ey))
        if 974 <= tick < 977:
            print("tie bracket", samples[-1], controls[-1])
    for rows in (samples, controls):
        print("opposite slopes", [t for t, a, b, c, d, *_ in rows if b < 0 < c])
    return samples, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    tests, checks = tables(trace(1, True), trace(-1, True))
    save("tests.csv", HEADER, tests)
    save("controls.csv", HEADER+EXTRA, checks)
