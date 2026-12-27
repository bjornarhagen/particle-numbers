"""A common collision inside a box of carriers with certified free evolution."""

import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, floor, sqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source582.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"582-quartic"/"quartic.py"
SPEC = spec_from_file_location("contact", SOURCE)
contact = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(contact)
finally:
    sys.dont_write_bytecode = old
m = contact.m
c = m.c
UP = c.UP
MASS = 9/8
TUBE = .001
SCALE = 10**12
FIRST, LAST = 920, 1152
H = Q(1, 65536)


def envelope(y, low):
    # Bound the L² coupling force throughout the slab by the 575 field bounds.
    eta, err = m.coefficients(y, low)
    ref = y[2]
    u = ref[0, :2].copy()
    u[0] += 1
    gap = float(np.max(c.mag(c.diff(u))))
    du = m.radius(ref[None, 1:, :2])[0]+m.bend(ref[None, :1, :2])[0]
    su = m.radius(eta[:, :, :2])+6*err
    slack = du+1.2*sum(su)+1e-6
    high = float(np.max(c.mag(u)))+slack
    small = max(0., float(np.min(c.mag(u)))-gap-slack)
    p = eta[:, :, 2:]
    norms = m.l2sum(p)
    size = m.l2sum(ref[None, :, 2:])[0]+1.2*sum(norms+err)+1e-6
    force = UP*2*size*(max(high**2-1, 1-small**2)+1e-9)

    # First difference controls one spatial derivative via the Fourier symbol.
    d = .5*(p-np.roll(p, 1, axis=-1))
    derivative = 101*(m.l2sum(d)+err)
    speed = m.l2sum(64*np.arange(13)[None, :, None, None]*p)+768*err
    energy = np.sqrt((MASS*(norms+err))**2+derivative**2+speed**2)
    slope = UP*np.sum(np.arange(1, 6)*energy)+1e-12
    return slope, force


def perimeter():
    return ([(j, -80) for j in range(226, 234)]
            + [(234, k) for k in range(-80, 48)]
            + [(j, 48) for j in range(234, 226, -1)]
            + [(226, k) for k in range(48, -80, -1)])


def initial(sign, details):
    # This inner box lies entirely in the first of the two final slabs.
    slab, y, low, error = next(m.steps(sign, details))
    assert slab == 0 and error < 4e-8
    assert m.curvature(y, low)/(8*512**2) < 1.2e-7
    pairs = {j: np.array([m.value(z, j/256) for z in y]) for j in range(226, 235)}

    def sample(j, k):
        return np.einsum("i,i...->...", m.weights(k), pairs[j])

    edge = {key: m.read(*sample(*key)) for key in perimeter()}
    slope, force = envelope(y, low)
    # Half a cell in amplitude. The earliest release is a full cell earlier.
    radius = UP*(MASS*4e-8+1e-8+slope/32+1.001*force/8192)
    print(sign, "amplitude derivative", slope, "coupling force", force,
          "cell radius", radius, flush=True)
    cells = []
    for j in (228, 230, 232, 234):
        for k in (-64, -32, 0, 32):
            pos, speed = sample(j, k)
            cells.append((j, k, (pos, np.zeros_like(pos), speed)))
    return edge, cells, radius


def free_slab(state):
    """569 restricted to two real components and the free cubic force."""
    hi, low, velocity = state
    y = np.empty((13, 2, m.N))
    radial = np.empty_like(y)
    y[0], y[1] = hi, velocity/64
    high = middle = lap_error = curvature = timing = 0.
    maxima, norms = [], []
    for j in range(13):
        a = y[j]
        lap, err, top, mid = c.spatial(a, low if j == 0 else None)
        high += top
        middle += mid
        lap_error += err
        b = c.norm(lap)
        curvature += b+err
        if j < 11:
            x, w = c.convolution(y, y, j)
            radial[j] = -int(j == 0)-16*(x+w)
            f = c.convolution(radial, y, j)
            y[j+2] = (lap+f)/(4096*(j+1)*(j+2))
            timing += 4*c.UNIT*(b+c.norm(f))
        else:
            timing += b
        maxima.append(float(np.max(c.mag(a))))
        norms.append(c.norm(a))
    assert c.norm(low) < 1e-12 and high < 1e-8 and 6*middle < 1e-4
    peak = sum(maxima)+UP*6*c.DX**2*curvature/8+TUBE+1e-8
    size = sum(norms)+TUBE+1e-8
    assert peak < .2 and size < .35
    top = 1+48*peak**2
    growth = UP*(max(MASS**2-1, top-MASS**2)+1e-10)/(2*MASS)
    alias = 1.733*(12*high+128*6*middle**2)
    tail = c.envelope(np.zeros(13), np.array(maxima))
    arithmetic = 56*c.UNIT*(1+16*sum(maxima)**2)*sum(norms)+12*c.norm(low)
    defect = UP*(lap_error+alias+tail+timing+arithmetic)
    lip = UP*4*peak**2*size
    return y, growth, defect, norms, lip


def free_cell(state, theta, radius):
    # Equal absolute observation times correspond to a cell-specific phase.
    phase = 1-theta/256
    ranges = []
    diagnostics = np.zeros(4)
    for tick in range(FIRST, LAST+1):
        y, growth, defect, norms, lip = free_slab(state)
        x = growth/64
        assert 0 < x < 1
        radius = UP*(radius+defect/64)*(1+x+x*x/(2*(1-x/3)))
        assert radius < TUBE, (theta, tick, radius)
        pos = y[-1]
        for a in y[11::-1]:
            pos = a+phase*pos
        density = pos[0]*pos[0]+pos[1]*pos[1]
        value = c.DX*np.sum(density*density)
        width = UP*(lip*radius/MASS+5e-9)
        ranges.append((floor((value-width)*SCALE), ceil((value+width)*SCALE)))
        diagnostics = np.maximum(diagnostics, (growth, defect, radius, width))
        if tick < LAST:
            state, jump = c.endpoint(y, state[1], norms)
            radius += jump
    return np.array(ranges, dtype=np.int64), diagnostics


def trace(sign, details=False):
    edge, cells, radius = initial(sign, details)
    result = []
    maxima = np.zeros(4)
    for j, k, state in cells:
        bounds, stats = free_cell(state, j, radius)
        result.append(bounds)
        maxima = np.maximum(maxima, stats)
        if details:
            print(sign, "cell", j, k, stats, bounds[-1], flush=True)
    a = np.min(result, axis=0)[:, 0]
    b = np.max(result, axis=0)[:, 1]
    print(sign, "growth defect radius width maxima", maxima, flush=True)
    return edge, list(zip(map(int, a), map(int, b), strict=True))


def geometry(rows):
    path = [(a-x, b-y) for _, _, a, b, x, y in rows]
    winding, distance = 0, 10**20
    for (a, b), (x, y) in zip(path, path[1:]+path[:1], strict=True):
        area = a*y-b*x
        winding += int(b <= 0 < y and area > 0)-int(y <= 0 < b and area < 0)
        length = (a-x)**2+(b-y)**2
        distance = min(distance, a*a+b*b)
        if 0 < a*(a-x)+b*(b-y) < length:
            distance = min(distance, Q(area*area, length))
    print("winding", winding, "distance", sqrt(distance)*1e-10,
          "collision", winding != 0 and distance > 43000**2, flush=True)


def gap(plus, minus):
    return max(0, plus[0]-minus[1])-max(0, minus[0]-plus[1])


def tables(plus, minus):
    left, pos = plus
    right, neg = minus
    rows = [(*key, *left[key], *right[key]) for key in perimeter()]
    geometry(rows)
    controls = []
    for tick, (a, b) in enumerate(zip(pos, neg, strict=True), FIRST):
        e = gap(contact.expand(a, H), contact.expand(b, H))
        controls.append((tick, *a, *b, gap(a, b), e))
    return rows, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    print(name, len(rows), rows[0], rows[-1])


if __name__ == "__main__":
    main, checks = tables(trace(1, True), trace(-1, True))
    save("tests.csv", "theta x_tick Aplus Bplus Aminus Bminus", main)
    save("controls.csv", "tick plus_low plus_high minus_low minus_high Xgap Egap", checks)
