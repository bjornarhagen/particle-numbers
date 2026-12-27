"""Opposing packets in the full two-field PDE. Fourier splitting."""

import csv
from math import pi, sqrt
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
HEADER = ("kind g stop den t record scaled push right left overlap force").split()
DENOMINATORS = (16, 32, 64)
TIMES = (10, 18, 20)
SAMPLE = np.arange(-384, 384)/8


def bump(z):
    r = z*(pi/16)
    c = np.where(np.abs(z) < 8, np.cos(r), 0.)
    return c**16, -pi*c**15*np.sin(r)


def launch(x, kind, den):
    z, w = x+9, x-9
    f, df = bump(z)
    u = np.ones_like(x, dtype=complex)
    p = np.zeros_like(u)
    if kind in (0, 2):
        phase = (.7j if kind == 0 else -.7j)
        u = np.exp(phase*f)
        p = -phase*df*u
    if kind == 1:
        u += .15*f*np.cos(2*z)
        p += .15*(sqrt(6)*f*np.sin(2*z)-2/sqrt(6)*df*np.cos(2*z))
    f, df = bump(w)
    carrier = np.exp(-2j*w)/den if den else np.zeros_like(u)
    v = carrier*f
    q = carrier*(2/sqrt(5)*df-1j*sqrt(5)*f)
    return np.array([u, v, p, q])


def kick(state, h, g):
    u, v, p, q = state
    radial, size = 1-np.abs(u)**2, np.abs(v)**2
    p += h*(radial-g*size)*u
    q += h*(g*radial-1-16*size)*v


def wave_step(k, h):
    # Analytic linear wave propagation, including the zero mode.
    return np.cos(k*h), h*np.sinc(k*h/pi), -k*np.sin(k*h)


def drift(state, factors):
    c, s, m = factors
    spectrum = np.fft.fft(state)
    y, p = spectrum[:2], spectrum[2:]
    new = np.empty_like(spectrum)
    new[:2] = c*y+s*p
    new[2:] = m*y+c*p
    state[:] = np.fft.ifft(new)


class Simulation:
    def __init__(self, factor):
        self.size = factor*768
        self.rate = factor*64
        self.stride = factor
        self.x = np.arange(-self.size//2, self.size//2)*96/self.size
        self.k = 2*pi*np.fft.fftfreq(self.size, 96/self.size)
        # Cancel the third-order local error by composing three
        # time-reversible kick-drift-kick steps.
        a = 1/(2-2**(1/3))
        self.a = a/self.rate
        self.b = (1-2*a)/self.rate
        self.long = wave_step(self.k, self.a)
        self.reverse = wave_step(self.k, self.b)
        self.cache = {}
        self.balance = self.edge = self.travel = self.sign = 0.

    def evolve(self, state, g, duration):
        kick(state, self.a/2, g)
        for j in range(self.rate*duration):
            if j:
                kick(state, self.a, g)
            drift(state, self.long)
            kick(state, (self.a+self.b)/2, g)
            drift(state, self.reverse)
            kick(state, (self.a+self.b)/2, g)
            drift(state, self.long)
        kick(state, self.a/2, g)

    def energy(self, state, g):
        grad = np.fft.ifft(1j*self.k*np.fft.fft(state[:2]))
        u, v = state[:2]
        s = np.abs(v)**2
        pot = ((1-np.abs(u)**2-g*s)**2+(16-g*g)*s*s)/4+s/2
        kin = np.sum(np.abs(grad)**2 + np.abs(state[2:])**2)/2
        return (np.sum(pot)+kin)*96/self.size

    def save(self, state, expected, args, t):
        kind, g, stop, den = args
        now = self.energy(state, 0 if stop else g)
        if expected:
            self.balance = max(self.balance, abs(now/expected-1))
        edge = state[:, np.abs(self.x) >= 40]
        edge[0] -= 1
        self.edge = max(self.edge, np.max(np.abs(edge)))
        if kind == 0 and not den:
            f, df = bump(self.x+9-t)
            exact = np.exp(.7j*f)
            self.travel = max(self.travel, np.max(np.abs(state[0]-exact)),
                              np.max(np.abs(state[2]+.7j*df*exact)))
        self.cache[args+(t,)] = state[:, ::self.stride].copy()

    def run(self, kind, den, g):
        z = launch(self.x, kind, den)
        expected = self.energy(z, g)
        previous = 0
        for t in (10, 16, 18, 20):
            self.evolve(z, g, t-previous)
            self.save(z, expected, (kind, g, 0, den), t)
            if t == 16 and g and den in (16, 64) and kind != 2:
                extra = z.copy()
                work = g*np.sum((1-np.abs(z[0])**2)*np.abs(z[1])**2)*48/self.size
                for late in (18, 20):
                    self.evolve(extra, 0., 2)
                    self.save(extra, expected+work, (kind, g, 16, den), late)
            previous = t

    def compare(self, kind, g, stop, den, t):
        signal = 0 if kind == 2 else kind
        u, v = self.cache[signal, g, stop, den, t][:2]
        ref, probe = self.cache[-1, g, stop, den, t][:2]
        if kind == 2:
            # Conjugate both the initial field and its velocity in u.
            # The state and velocity of the other field should agree.
            target = self.cache[0, g, stop, den, t].copy()
            target[::2] = np.conj(target[::2])
            alt = self.cache[kind, g, stop, den, t]
            self.sign = max(self.sign, np.max(np.abs(alt-target)))
            probe = alt[1]
        a = u-ref
        free = self.cache[signal, 2, 0, 0, t][0]-1
        left, right = SAMPLE <= -2, SAMPLE >= 2

        def square(w):
            return np.sum(np.abs(w)**2)/8

        record = sqrt(square((v-probe)[left]))
        push = sqrt(square((a-free)[right]))
        signal_mass, probe_mass = square(a), square(v)
        overlap = square(a*v)/(signal_mass*probe_mass)
        force = (0 if stop else g)*sqrt(square((1-np.abs(u)**2)*v)/probe_mass)
        if not g:
            assert max(record, push) < 1e-9
        return (record, record*den**(1 if signal else 3), push*den**2,
                square(a[right])/signal_mass, square(v[left])/probe_mass,
                overlap, force)

    def tables(self):
        for kind in (0, 1):
            self.run(kind, 0, 2)
        for kind in (-1, 0, 1):
            for den in DENOMINATORS:
                self.run(kind, den, 2)
            self.run(kind, 16, 0)
        self.run(2, 16, 2)
        keys = [(kind, 2, 0, den, t) for kind in (0, 1)
                for den in DENOMINATORS for t in TIMES]
        keys += [(2, 2, 0, 16, t) for t in TIMES]
        keys += [(kind, 0, 0, 16, t) for kind in (0, 1) for t in TIMES]
        keys += [(kind, 2, 16, den, t) for kind in (0, 1)
                 for den in (16, 64) for t in (18, 20)]
        result = {k: self.compare(*k) for k in keys}
        print("grid", self.size, "energy", self.balance, "edge", self.edge,
              "traveler", self.travel, "sign", self.sign, flush=True)
        assert self.balance < 1e-5 and self.edge < 1e-7
        assert self.travel < 1e-6 and self.sign < 1e-9
        return result


def assess(rows):
    misses = []
    for kind in (0, 1):
        for t in (18, 20):
            for den in DENOMINATORS:
                current = rows[kind, 2, 0, den, t]
                early = rows[kind, 2, 0, den, 10]
                m, _, push, right, left, overlap, force = current
                if not (right > .75 and left > .9 and overlap < early[5]/10):
                    misses.append(("separation", kind, den, t))
                if min(m/1e-9, push/den**2/1e-8) <= 1:
                    misses.append(("minimum response", kind, den, t))
                if den != 32 and rows[kind, 2, 16, den, t][0] <= m/2:
                    misses.append(("switch", kind, den, t))
            larger = rows[kind, 2, 0, 32, t]
            smaller = rows[kind, 2, 0, 64, t]
            ratio, recoil = larger[0]/smaller[0], 4*larger[2]/smaller[2]
            print("kind", kind, "time", t, "record and push ratios", ratio, recoil)
            lo, hi = (1.8, 2.2) if kind else (7, 9)
            if not (lo < ratio < hi and 3.5 < recoil < 4.5):
                misses.append(("scaling", kind, t))
    print("misses", misses)


if __name__ == "__main__":
    coarse = Simulation(1).tables()
    fine = Simulation(2).tables()
    changes = []
    for key in fine:
        for i, (old, new) in enumerate(zip(coarse[key], fine[key])):
            limit = (1e-7 if i else 1e-10)+.005*abs(new)
            changes.append(abs(old-new)/limit)
            assert abs(old-new) <= limit, (key, i, old, new)
    print("largest change / tolerance", max(changes))
    assess(fine)
    for name, keys in (("tests.csv", list(fine)[:18]), ("controls.csv", list(fine)[18:])):
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(HEADER)
            for key in keys:
                val = fine[key]
                out.writerow((*key, round(val[0]*1e11), *(round(z*1e7) for z in val[1:])))
        print(name, len(keys))
