"""Independent finite-difference evolution and reconstruction from port scans."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import pi, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay551.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"551-packets"/"check.py"
SPEC = spec_from_file_location("replay551", SOURCE)
fd = module_from_spec(SPEC)
SPEC.loader.exec_module(fd)
ANGLES = np.arange(16)*pi/8
LAG = np.cos(ANGLES)+1j*np.sin(ANGLES)


class Ring(fd.Difference):
    def __init__(self, radius, level):
        self.size = radius*96*level
        self.length = 2*pi*radius
        self.cells = self.size/self.length
        self.rate = 128*level
        # Same 12th-order stencil as 551, rescaled to a new spacing.
        relative = [12/7, -15/56, 10/189, -1/112, 2/1925, -1/16632]
        self.weights = [c*self.cells**2 for c in relative]

    def initial(self, mode, arm, radius):
        angle = np.arange(self.size)*2*pi/self.size
        x = radius*angle
        if arm == 1 and mode != 2:
            offset = pi+(pi/4 if mode == 3 else 0.)
        else:
            offset = 0.
        b = .38+.32*np.cos(angle+offset)
        u = np.cos(x)+1j*np.sin(x)
        velocity = np.sqrt(2+16*b*b) if mode != 4 else sqrt(2+16*.38**2)
        return np.array((u, b*u)), np.array((1j*u, 1j*b*velocity*u))

    def balance(self, y, p, g):
        charges = np.mean(y.real*p.imag-p.real*y.imag, axis=1)
        return np.array([self.energy(y, p, g)/self.length, *charges])

    def tick(self, y, p, g):
        # 551's field update on a 1/16 observation interval.
        h = 1/self.rate
        for _ in range(self.rate//16):
            a = self.field(y, g)
            b = self.field(y+h*p/2, g)
            c = self.field(y+h*p/2+h*h*a/4, g)
            d = self.field(y+h*p+h*h*b/2, g)
            y += h*p+h*h*(a+b+c)/6
            p += h*(a+2*b+2*c+d)/6


def fit(a, b, normalization, weights=1.):
    # Infer the harmonic from both ports at all phases, without
    # evaluating the cross product of the two input profiles.
    ref = LAG[:, None]*b
    plus = np.sum(weights*fd.size2(a+ref), axis=1)/(2*normalization)
    minus = np.sum(weights*fd.size2(a-ref), axis=1)/(2*normalization)
    diff = plus-minus
    mass = np.mean(plus+minus)
    coeff = np.sum(LAG.conj()*diff)/8
    assert np.max(np.abs(plus+minus-mass)) < 1e-8
    assert np.max(np.abs(diff-(LAG*coeff).real)) < 1e-8
    return mass, coeff


def observe(first, second, mode):
    u, v = first
    a, b = second
    total = np.sum(fd.size2(u)+fd.size2(a))
    w, c = fit(u, a, total)
    assert abs(w-1) < 1e-8
    f, h = np.fft.fft([u, a], norm="ortho")
    even, ce = fit(f[::2], h[::2], total)
    odd, co = fit(f[1::2], h[1::2], total)
    assert abs(even+odd-1) < 1e-8 and abs(c-ce-co) < 1e-8
    den = fd.size2(v)+fd.size2(b)
    mask = np.divide(fd.size2(v), den, where=den > 0, out=np.full(len(u), .5))
    m, cm = fit(u, a, total, mask)
    remaining, cr = fit(u, a, total, 1-mask)
    assert abs(m+remaining-1) < 1e-8 and abs(c-cm-cr) < 1e-8
    same, constant = fit(u, a, total, np.mean(mask))
    assert abs(constant-same*c) < 1e-8
    if mode in (0, 1, 4):
        assert max(abs(c.imag), abs(ce-even), abs(co+odd),
                   abs(cr-cm.conjugate()), abs(m-.5)) < 1e-8
    if mode in (1, 2):
        assert abs(c-1) < 1e-8
    return [total/len(u), c.real, c.imag, even, ce.real, ce.imag,
            co.real, co.imag, m, cm.real, cm.imag]


def propagate(mode, radius, factor):
    method = Ring(radius, factor)
    arms = [method.initial(mode, a, radius) for a in (0, 1)]
    g = 0 if mode == 1 else 2
    before = [method.balance(y, p, g) for y, p in arms]
    error = 0.
    data = []
    for tick in range(225):
        if tick:
            for i, (y, p) in enumerate(arms):
                method.tick(y, p, g)
                err = method.balance(y, p, g)-before[i]
                error = max(error, np.max(np.abs(err)))
        data.append(observe(arms[0][0], arms[1][0], mode))
    return np.array(data), error


def replay(details):
    misses = []
    for name, grid in (("tests.csv", [(0, 12), (0, 24)]),
                       ("controls.csv", [(n, 24) for n in range(1, 5)])):
        with (ROOT/name).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == ("mode R l total re im even even_re even_im odd_re "
                                    "odd_im mask mask_re mask_im").split()
            saved = [list(map(int, row)) for row in reader]
        assert len(saved) == 225*len(grid)
        for index, (mode, radius) in enumerate(grid):
            rows = saved[225*index:225*(index+1)]
            assert all(len(row) == 14 and row[:3] == [mode, radius, tick]
                       for tick, row in enumerate(rows))
            low, balance1 = propagate(mode, radius, 1)
            high, balance2 = propagate(mode, radius, 2)
            change = np.max(np.abs(low-high))
            cross = np.max(np.abs(high-np.array(rows)[:, 3:]*1e-7))
            assert max(change, balance1, balance2, cross) < 1e-5, (
                mode, radius, change, balance1, balance2, cross)
            re, im = high[:, 1], high[:, 2]
            small = np.flatnonzero(np.hypot(re, im) < .03)
            if mode == 0 and radius == 24:
                if min(re) >= 0 or not len(small):
                    misses.append("sign or contrast")
                elif np.hypot(*high[small[0], 9:])/high[small[0], 8] <= .4:
                    misses.append("mask")
            if mode == 3 and max(np.hypot(high[:, 6]+1-high[:, 3], high[:, 7])) <= .01:
                misses.append("shift control")
            if details:
                print(mode, radius, "balance", balance1, balance2, "change", change,
                      "cross", cross, "first <.03", small[:1].tolist(), flush=True)
    print("553 verified 450 single-launch and 900 control scans, misses", misses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
