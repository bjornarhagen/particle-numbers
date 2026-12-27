"""Uniform fourth moments and short-contact receiver energy enclosures."""

import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, floor, isqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source575.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"575-enclosure"/"enclosure.py"
SPEC = spec_from_file_location("enclosure", SOURCE)
m = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(m)
finally:
    sys.dont_write_bytecode = old

U = 10**12
UP = m.UP


def norms(z):
    # Grid L² norms, one per amplitude and time coefficient.
    return UP*np.sqrt(np.sum(z*z, axis=(2, 3))*m.DX)+m.c.TINY


def cutoff(z, total):
    # The symbol of D is at least 1/2 outside the retained band.
    limit = 1.
    for k in range(1, 12):
        a = .5*(z-np.roll(z, 1, axis=-1))
        z = .5*(a-np.roll(a, -1, axis=-1))
        limit = min(limit, UP*2**k*(np.sum(norms(z))+3*k*m.c.UNIT*total))
    return limit


def bending(size, axis):
    order = np.arange(len(size))[..., None] if axis == 0 else np.arange(size.shape[1])
    first = UP*np.sum(order*size)
    second = UP*np.sum(order*(order-1)*size)
    bound = UP*(.54*first**2+.055*second)
    return UP*bound/(8*(32 if axis == 0 else 64)**2)


def powers(x, degree):
    y = np.ones((len(x), degree+1))
    for i in range(degree):
        y[:, i+1] = y[:, i]*x
    return y


def grid(coef):
    powers_t = powers(np.arange(65)/64, 12)
    values = []
    for weights in powers(np.arange(-32, 33)/32, 5):
        time = np.einsum("i,ijkl->jkl", weights, coef)
        v = np.einsum("ij,jkl->ikl", powers_t, time)
        density = np.sum(v*v, axis=1)
        values.append(m.DX*np.sum(density*density, axis=1))
    return np.array(values)


def wave(sign, verbose=False, audit=None):
    rows = []
    for slab, y, low, r in m.steps(sign, verbose):
        assert r < 4e-8 and max(m.c.norm(z) for z in low) < 1e-12
        # Define a new polynomial by the computed high-part coefficients.
        coef = np.einsum("ik,kjln->ijln", m.C, y[:, :, 2:])
        size = norms(coef)
        total = UP*np.sum(size)
        tail = cutoff(coef, total)
        assert total < .30 and tail < 1e-8
        x_error, t_error = (bending(size, axis) for axis in (0, 1))
        padding = ceil(U*UP*(7e-9+x_error+t_error))
        values = grid(coef)
        print(sign, slab, "energy radius", r, "sum", total, "tail", tail,
              "X", values.min(), values.max(), "chords", x_error, t_error,
              "padding", padding, flush=True)
        if audit is not None:
            audit(sign, slab, y, values, padding)
        for tick, row in enumerate(values, -32):
            rows.append((sign, slab, tick, round(U*min(row)), round(U*max(row)), padding))
    return rows


def interval(rows):
    return min(r[3]-r[5] for r in rows), max(r[4]+r[5] for r in rows)


def expand(bounds, h):
    # Error relative to the release integral, normalized by 2h².
    lo, hi = bounds
    root = Q(1+isqrt(hi*U), U)
    eta = Q(3, 5)*h+h*h
    widen = ceil(U*(2*root*eta+eta**2+h**2/4))
    return max(0, lo-widen), hi+widen


def controls(rows):
    initial = [interval([r for r in rows if r[0] == sign]) for sign in (1, -1)]
    data = []
    for p in [0]+list(range(10, 25)):
        h = Q(1, 2**p) if p else Q(0)
        (a, b), (x, y) = [expand(bounds, h) for bounds in initial]
        gap = max(a-y, x-b)
        raw = floor(2*h*h*gap*10**18)
        print("p", p, "gap", gap/U, "raw", raw/10**30, flush=True)
        data.append((p, a, b, x, y, gap, raw))
    return data


def save(name, columns, rows):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    rows = wave(1, True)+wave(-1, True)
    bounds = controls(rows)
    save("tests.csv", "rho slab x_tick minimum maximum padding", rows)
    save("controls.csv", "power plus_low plus_high minus_low minus_high gap raw", bounds)
