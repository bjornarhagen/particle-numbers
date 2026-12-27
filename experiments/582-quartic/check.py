"""Replay bounds, reverse the grid evaluation order and simulate the receiver."""

import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SPEC = spec_from_file_location("quartic", ROOT/"quartic.py")
driver = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(driver)
finally:
    sys.dont_write_bytecode = old
m = driver.m
path = ROOT/"replay566.py"
fd = m.load("independent", path if path.exists() else ROOT.parent/"566-invariants"/"check.py")
UNIT = 10**12


def read(name, header, n):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        data = [tuple(map(int, r)) for r in rows]
    assert len(data) == n and all(len(r) == len(header.split()) for r in data)
    return data


def constants():
    assert (m.N, m.c.RATE, m.c.DEGREE, m.BASE) == (3073, 64, 12, 919)
    assert max(np.sum(abs(m.C), axis=1)) < 500
    assert 10*m.c.UNIT*6*500*30+3.2e-12 < 2e-10
    assert 12*.21**2 < .54 and 4*.21**2*.31 < .055
    assert .055*(4e-8+2e-10+2e-8)+1e-10 < 7e-9
    assert m.CHARGE < .066 and 2.5*.066/(1-9/64) < .2 and .64**2 > .4
    t = 1/512
    assert (.64*t)**2/96+.64*t*1.28 < .05**2
    assert .45*.64 < .30
    assert 4/1024**2 < 1e-5
    assert (2.01*1e-5+2*.25**2)*1.00001 < .14
    assert (.25**2+.5*2.01*1.00001)*10*.07 < 1
    assert 96*(.07*2.01)**2/8 < .25


def verify_bounds(data, controls):
    # Work in decimal units for the square-root estimate, then exact fractions.
    base = []
    for rows in (data[:130], data[130:]):
        lo = min(r[3]-r[5] for r in rows)
        hi = max(r[4]+r[5] for r in rows)
        with localcontext() as ctx:
            ctx.prec = 60
            root = int((Decimal(hi)*UNIT).sqrt())+1
        assert (root-1)**2 <= hi*UNIT < root**2
        base.append((lo, hi, root))
    for p, row in zip([0]+list(range(10, 25)), controls, strict=True):
        values = []
        for lo, hi, root in base:
            h = Q(1, 2**p) if p else Q(0)
            error = h*(Q(6, 10)+h)
            delta = error*(2*root+UNIT*error)+UNIT*h*h/4
            amount = -((-delta.numerator)//delta.denominator)
            values += [max(0, lo-amount), hi+amount]
        gap = max(values[0]-values[3], values[2]-values[1])
        raw = (gap*2*10**18)//4**p if p else 0
        assert row == (p, *values, gap, raw)
    print("release and p=16 predictions", controls[0][5] > 0, controls[7][5] > 0)


def grid(sign, slab, y, values, padding):
    # Time by Horner, then direct interpolation at all 65 amplitudes.
    weights = np.array([m.weights(16*i) for i in range(-32, 33)])
    difference = 0.
    for j in range(65):
        v = y[:, -1, 2:]
        for coeff in y[:, 11::-1].transpose(1, 0, 2, 3):
            v = coeff[:, 2:]+(j/64)*v
        samples = np.einsum("ij,jkl->ikl", weights, v)
        x = np.sum((samples[:, 0]**2+samples[:, 1]**2)**2, axis=1)*(96/3073)
        difference = max(difference, np.max(abs(x-values[:, j])))
    assert difference < 1e-12 and padding >= 7000
    print(sign, slab, "second grid evaluation discrepancy", difference, flush=True)
    for i in (-32, 0, 32):
        for j in (0, 64):
            grid.samples[sign, i, slab+j//64] = values[i+32, j]


def rk4(sim, z, p, g, dt):
    # Physical carrier, and receiver displacement C-1 to avoid cancellation.
    def force(y):
        a = sim.laplace(y)
        d = 2*y[0].real+abs(y[0])**2
        w = abs(y[1])**2
        a[0] -= (d+g*w)*(1+y[0])
        a[1] -= (1+g*d+16*w)*y[1]
        return a

    a = force(z)
    second = p+dt*a/2
    b = force(z+dt*p/2)
    third = p+dt*b/2
    c = force(z+dt*second/2)
    fourth = p+dt*c
    d = force(z+dt*third)
    z += dt*(p+2*second+2*third+fourth)/6
    p += dt*(a+2*b+2*c+d)/6


def receiver(sim, y, p, h):
    d = 2*y[0].real+abs(y[0])**2
    kinetic = .5*(abs(p[0])**2-(y[0].conj()*sim.laplace(y)[0]).real)
    energy = np.sum(kinetic+.25*d*d)
    work = -np.sum(d*abs(y[1])**2)
    return np.array([energy, work])/(sim.cells*2*h*h)


def independent(controls):
    worst = drift = 0.
    for index, sign in enumerate((1, -1)):
        for i in (-32, 0, 32):
            sim = fd.Flux(24, 512)
            alpha = .7336+.002*i/32
            y, p = sim.begin((96/11, 0, alpha*100, 66, 1, sign))
            for k in range(3):
                sim.advance(y, p, 2, Q(919 if not k else 1, 8))
                x = np.sum(abs(sim.b*y[1])**4)/sim.cells
                worst = max(worst, abs(x-grid.samples[sign, i, k]))
                for row in (controls[1], controls[7]):
                    h = 2.**(-row[0])
                    for delay in (0., h):
                        z, w = np.zeros_like(y), np.zeros_like(p)
                        z[1], w[1] = sim.b*y[1], sim.b*p[1]
                        if delay:
                            rk4(sim, z, w, 0, delay)
                        assert np.max(abs(receiver(sim, z, w, h))) == 0
                        rk4(sim, z, w, 2, h)
                        obs = receiver(sim, z, w, h)
                        lo, hi = row[1+2*index:3+2*index]
                        assert lo/UNIT <= min(obs) <= max(obs) <= hi/UNIT
                        if i == 0 and k == 1 and row[0] == 16 and delay:
                            for _ in range(512):
                                rk4(sim, z, w, 0, 1/512)
                            later = receiver(sim, z, w, h)[0]
                            drift = max(drift, abs(later-obs[0]))
                            print("free propagation", sign, x, obs, later, flush=True)
    print("finite difference X change", worst, "normalized energy drift", drift)
    assert worst < 1e-8 and drift < 1e-8


def verify(details):
    constants()
    data = read("tests.csv", "rho slab x_tick minimum maximum padding", 260)
    controls = read("controls.csv", "power plus_low plus_high minus_low minus_high gap raw", 16)
    verify_bounds(data, controls)
    grid.samples = {}
    reports = [r for sign in (1, -1) for r in driver.wave(sign, details, grid)]
    for a, b in zip(reports, data, strict=True):
        assert a[:3] == b[:3] and max(abs(x-y) for x, y in zip(a, b, strict=True)) <= 1
        assert 0 < b[3] <= b[4]
    independent(controls)
    print("582 verified", len(data), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
