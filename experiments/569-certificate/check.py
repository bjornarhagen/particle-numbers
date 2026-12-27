"""Replay the shared certificate, independently test its polynomial and geometry."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, exp, factorial, hypot, pi, sqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent


def load(name, path):
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = spec_from_file_location(name, path)
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.dont_write_bytecode = old


c = load("polynomial", ROOT/"certificate.py")
old = ROOT/"replay566.py"
flux = load("exchange", old if old.exists() else ROOT.parent/"566-invariants"/"check.py")


def constants():
    assert (c.N, c.RATE, c.DEGREE, c.ORDER) == (3073, 64, 12, 11)
    assert 2**-53 < c.UNIT < 1.13e-16
    assert c.UP >= 1+1e-8 and c.TUBE <= .00005
    term = Q(4)
    for k, x in enumerate(c.WEIGHTS, 1):
        assert abs(Q(x)/term-1) < Q(c.UNIT)
        term *= Q(2*k*k, (k+1)*(2*k+1))
    assert Q(3141, 1000)*c.N/96 > 100
    assert Q(3142, 1000)**2 < 10 and Q(1733, 1000)**2 > 3
    assert Q(16**181, factorial(181)) < Q(1, 10**90)
    deriv = 200*Q(factorial(15), 2**15)
    assert 20*deriv/100**14 < Q(1, 10**16)
    assert Q(comb(32, 16)*16, 4**16) == c.J
    assert 5*c.J**2 > (.0055*900)**2
    assert hypot(.17*(1+16*.16**2), .17) < 60*.0055
    assert 2*.002+.000121 < .00446 and 2.38+.002 < 2.5


def geometry(data):
    plus = [complex(*r[2:4]) for r in data if r[0] == 1]
    minus = [complex(*r[2:4]) for r in data if r[0] == -1]
    # Start at the top right. Count crossings of the positive vertical ray.
    vertices = ([z-minus[-1] for z in reversed(plus[1:])]
                + [plus[0]-z for z in reversed(minus[1:])]
                + [z-minus[0] for z in plus[:-1]]
                + [plus[-1]-z for z in minus[:-1]])
    winding, closest = 0, 10**20
    for a, b in zip(vertices, vertices[1:]+vertices[:1], strict=True):
        x, y, dx, dy = map(int, (a.real, a.imag, b.real-a.real, b.imag-a.imag))
        if dx or dy:
            t = min(1, max(0, Q(-x*dx-y*dy, dx*dx+dy*dy)))
            closest = min(closest, (x+t*dx)**2+(y+t*dy)**2)
        if x <= 0 < x+dx or x+dx <= 0 < x:
            axis = y-Q(dy*x, dx)
            if axis > 0:
                winding += 1 if dx < 0 else -1
    print("independent winding", winding, "clearance", sqrt(closest)*1e-10)
    assert winding == -1 and closest > 44600000**2


def read(name, columns, count):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        data = [tuple(map(int, row)) for row in rows]
    assert len(data) == count and all(len(r) == len(columns.split()) for r in data)
    return data


def previous(sign, rows, controls):
    m = flux.Flux(24, 512)
    y, p = m.begin((30, -5, 68, 71, 1, sign))
    m.advance(y, p, 2, 96)
    intensity = abs(y[1, 46*m.cells]/30)**2
    assert abs(intensity-controls[8]*1e-12) < 1e-8
    m.advance(y, p, 2, rows[0][1]//64-96)
    discrepancy = 0.
    for j, values in enumerate(rows):
        if j:
            m.advance(y, p, 2, Q(1, 64))
        E, P, charge = m.values(y, p)[0]
        gap = hypot(E/abs(charge)-values[2]*1e-10, P/abs(charge)-values[3]*1e-10)
        discrepancy = max(gap, discrepancy)
    print("sign", sign, "independent finite difference discrepancy", discrepancy, flush=True)
    assert discrepancy < 1e-6


def total(a):
    # Sum of coefficient L² norms with a conservative reduction guard.
    value = np.sqrt(np.sum(a*a, axis=(1, 2))*(96/3073))
    return float(np.sum(value))*1.000001+1e-100


def product_at(a, b, j):
    lo, hi = max(0, j+1-len(b)), min(j+1, len(a))
    return np.einsum("ijk,ijk->jk", a[lo:hi], b[j+1-hi:j+1-lo][::-1])


def direct(y):
    """Defect of an alternate candidate dropping all low parts.

    Compute the actual defect coefficients through cubic degree.
    No force or spatial operators are borrowed from certificate.py.
    """
    S = total(y)
    assert S < 20
    z = y
    lap = np.zeros_like(y)
    c0 = 4.
    high = middle = 1e100
    for j in range(1, 13):
        z = (np.roll(z, -1, axis=-1)-z)*.5
        z = (np.roll(z, 1, axis=-1)-z)*.5
        bound = total(z)+(2*j+1)*1.13e-16*S
        high = min(high, 2**j*bound)
        middle = min(middle, 7**j*bound)
        if j < 12:
            lap -= c0*z
            c0 *= 2*j*j/((2*j+1)*(j+1))
    lap *= (3073/96)**2
    lap_error = 10300*(bound+70*1.13e-16*S)
    assert middle < 1e-5
    alias = 1.74*(12*high+768*middle**2)
    data = y.copy()
    data[0, 0] += 1
    u = np.hypot(data[:, 0], data[:, 1])
    v = np.hypot(data[:, 2], data[:, 3])
    assert np.sum(np.max(u, axis=1)) < 2.4 and np.sum(np.max(v, axis=1)) < .18
    poly = np.empty((25, 4, 3073))
    for j in range(25):
        x, a, w, b = product_at(data, data, j)
        poly[j, :2] = int(j == 0)-(x+a)-2*(w+b)
        poly[j, 2:] = int(j == 0)-2*(x+a)-16*(w+b)
    defect = np.empty((37, 4, 3073))
    for j in range(37):
        defect[j] = product_at(data, poly, j)
    defect[:13] += lap
    for j in range(2, 13):
        defect[j-2] -= (4096*j*(j-1))*y[j]
    residual = 1.000001*(total(defect)+lap_error+alias+1e-11)
    assert total(lap) < 50 and total(defect) < 1e-8
    bend = 6*(96/3073)**2*(total(lap)+1e-7)/8
    change = np.sum(np.max(u[1:], axis=1))+bend+.000051
    largest = np.max(u[0])+change
    dx = data[0, :2]-np.roll(data[0, :2], 1, axis=1)
    smallest = max(0., np.min(u[0])-change-np.max(np.hypot(*dx))/2)
    probe = np.sum(np.max(v, axis=1))+bend+.000051
    assert largest < 1.75 and probe < .15
    d1, d2 = 3*largest**2+2*probe**2-1, 2*largest**2+48*probe**2-1
    top = .5*(d1+d2+hypot(d1-d2, 8*largest*probe))
    return residual, top+1e-8, smallest**2-1-1e-8


def jump(y, state):
    # Compare direct right endpoints with the next uncorrected polynomial.
    vel = np.arange(1, 13)[:, None, None]*64*y[1:]
    q = np.sum(y, axis=0)-state[0]
    p = np.sum(vel, axis=0)-state[2]
    assert total(vel) < 20
    return 102*(total(q[None])+2e-15*total(y))+total(p[None])+2e-15*total(vel)


def verify(sign, rows, ctrl, details):
    assert ctrl[:4] == (sign, 3073, 64, 12)
    start, stop = (7424, 7936) if sign > 0 else (6592, 7040)
    assert [r[:2] for r in rows] == [(sign, t) for t in range(start, stop+1)]
    state = c.launch(sign)
    old = 1.
    original = np.array([1e-15, 0., 0.])
    other = 1e-13
    exponent = worst = alternate = 0.
    sample = None
    for tick in range(0, stop, 8):
        y, mass, growth, pieces, norms = c.slab(state)
        # Recompute the growth bound and a second residual on this candidate.
        residual, hi, lo = direct(y)
        worst = max(worst, residual)
        g = max(hi-mass**2, mass**2-lo)/(2*mass)
        change = max(mass/old, 1.)
        other = 1.000001*exp(g/64)*(other*change+residual/64)
        original *= change
        original[-1] += sum(pieces)/64
        z = growth/64
        original *= c.UP*(1+z+z*z/(2*(1-z/3)))
        exponent += z
        radius = c.UP*sum(original)
        alternate = max(alternate, other)
        assert other < .00005 and radius < .00005
        if tick+8 == 6144:
            intensity = sum(float(sum(v))**2 for v in y[:, 2:, 0].T)
            assert abs(intensity-ctrl[8]*1e-12) < 2e-12
            assert abs(.31*radius+1e-10-ctrl[9]*1e-12) < 2e-12
            sample = (intensity, .31*other+1e-10)
        if tick >= start:
            for r in rows[tick-start:tick-start+8+int(tick+8 == stop)]:
                a, b = c.detector_read(y, (r[1]-tick)/8)
                assert hypot(a-r[2]*1e-10, b-r[3]*1e-10) < 2e-10
                assert abs(60*radius+1e-6-r[4]*1e-12) < 3e-12
                assert 0 < r[4] <= 2*10**9 and a < 2.38
                assert 60*other+1e-6 < .002
        if tick+8 < stop:
            state, debit = c.endpoint(y, state[1], norms)
            original[1] += debit
            other += jump(y, state)
        if details and (tick+8) % 512 == 0:
            print(sign, "time", (tick+8)//512, "original", radius, "alternate", other,
                  "direct defect", residual, flush=True)
        old = mass
    assert abs(ctrl[4]*1e-6-c.UP*exponent) < 2e-6
    assert np.max(abs(original*c.UP-np.array(ctrl[5:8])*1e-15)) < 3e-15
    print(sign, "max direct residual", worst, "max alternate energy radius", alternate,
          "readout bound", 60*alternate+1e-6, "extra", sample, flush=True)
    return sample


def run(details):
    constants()
    tests = read("tests.csv", "rho tick A B error", 962)
    controls = read("controls.csv", "rho N rate degree exponent initial jumps residual intensity error", 2)
    geometry(tests)
    samples = []
    for sign, part, ctrl in zip((1, -1), (tests[:513], tests[513:]), controls, strict=True):
        samples.append(verify(sign, part, ctrl, details))
        previous(sign, part, ctrl)
    (p, a), (q, b) = samples
    print("extra intensity gap", abs(p-q), "sum of alternate error bounds", a+b)
    assert q+b < .00083 < p-a
    print("569 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    run(parser.parse_args().details)
