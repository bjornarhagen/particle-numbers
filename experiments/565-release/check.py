"""Finite differences on the scaled detector, with separate reversal tests."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay556.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"556-parity"/"check.py"
SPEC = spec_from_file_location("replay556", SOURCE)
probe = module_from_spec(SPEC)
SPEC.loader.exec_module(probe)
fd = probe.fd
PAIR = (28, -4, 65, 72)


def length(y):
    return np.sqrt(np.vdot(y, y).real/8)


def measurement(v, displacement):
    power = fd.size2(v)
    k = 317+displacement
    return (power[k], 2-(power[k-4]+power[k+4])/power[k],
            power[k-1]/power[k]-power[k+1]/power[k])


class Replay(probe.Scaled):
    def begin(self, tag):
        n, a, amp, ref, s, r = tag
        self.b = 1/n
        y, p = fd.incident(self.x, 3, 1.)
        u, du = fd.shape(self.x+9-a*.125)
        v, dv = fd.shape(self.x-9)
        angle = (s*amp*u+r*ref*v)/100
        y[0] = np.cos(angle)+1j*np.sin(angle)
        p[0] = 1j*y[0]*(r*ref*dv-s*amp*du)/100
        self.start = self.true_energy(y, p, 2)
        return y, p

    def advance(self, y, p, g, ticks):
        # RK4 stages on the pair (fields, velocities). Time in eighths.
        dt = 1/self.rate
        for _ in range(self.rate*ticks//8):
            a = self.field(y, g)
            b = self.field(y+dt*p/2, g)
            c = self.field(y+dt*p/2+dt*dt*a/4, g)
            d = self.field(y+dt*p+dt*dt*b/2, g)
            y += dt*p+dt*dt*(a+b+c)/6
            p += dt*(a+2*b+2*c+d)/6

    def sample_state(self, y, p, g):
        expected = self.start if g else self.off
        self.drift = max(self.drift, abs(self.true_energy(y, p, g)/expected-1))
        tails = y[:, self.edge]
        tails[0] -= 1
        self.boundary = max(self.boundary, np.max(abs(tails)), np.max(abs(p[:, self.edge])))
        return np.stack((y[:, ::self.sample], p[:, ::self.sample]))

    def switch(self, y, p):
        jump = self.b**2*np.dot(1-fd.size2(y[0]), fd.size2(y[1]))/self.cells
        assert abs(self.true_energy(y, p, 0)-self.true_energy(y, p, 2)-jump) < 1e-12
        self.off = self.start+jump

    def series(self, r, controls):
        tag = PAIR+(1, r)
        y, p = self.begin(tag)
        self.run(y, p, 2, 12)
        for q in range(48, 81):
            self.sample_state(y, p, 2)
            self.switch(y, p)
            field, velocity = y.copy(), p.copy()
            self.advance(field, velocity, 0, 2*(80-q))
            final = self.sample_state(field, velocity, 0)
            controls[(1, *tag, q, 0, 0)] = measurement(final[0, 1], 0)
            if q < 80:
                self.advance(y, p, 2, 2)

    def run_trial(self, tag, fields, reverse, controls):
        y, p = self.begin(tag)
        start = self.sample_state(y, p, 2)
        self.run(y, p, 2, 16)
        release = self.sample_state(y, p, 2)
        self.switch(y, p)
        for g in (2, 0):
            z, w = y.copy(), p.copy()
            self.run(z, w, g, 2)
            middle = self.sample_state(z, w, g)
            if not g:
                z1, w1 = z.copy(), w.copy()
                for j in (-1, 0, 1):
                    self.advance(z1, w1, g, 15 if j == -1 else 1)
                    sample = self.sample_state(z1, w1, g)[0, 1]
                    for i in (-1, 0, 1):
                        controls[(0, *tag, 64, j, i)] = measurement(sample, i)
            self.run(z, w, g, 2)
            end = self.sample_state(z, w, g)
            fields[(*tag, g)] = np.array([release, middle, end])
            flips = np.array([1., -1.])[:, None, None]
            errors = []
            for sign in (-1, 1):
                field, speed = z.copy(), w.copy()
                speed[1] *= sign
                self.run(field, speed, g, 4)
                record = self.sample_state(field, speed, g)
                errors.append(length((release-record*flips)[:, 1]))
            reverse[(*tag, g)] = errors
            if g:
                w *= -1
                self.run(z, w, g, 4)
                both = length(release-self.sample_state(z, w, g)*flips)
                self.run(z, w, g, 16)
                initial = length(start-self.sample_state(z, w, g)*flips)
                reverse[tag] = [both, initial]


def simulate(cells, rate, details):
    method = Replay(cells, rate)
    fields, reverse, controls = {}, {}, {}
    for n in (28, 56):
        for a, amp, s, r in product((-4, 4), (65, 72), (-1, 1), (-1, 1)):
            tag = n, a, amp, 137-amp, s, r
            method.run_trial(tag, fields, reverse, controls)
        if details:
            print(cells, n, "completed launches", flush=True)
    for r in (1, -1):
        method.series(r, controls)

    def normalized(key):
        intensity = fd.size2(fields[key][2, 0, 1, fd.L])
        return intensity/length(intensity)

    rows = {}
    for key, data in fields.items():
        n, a, amp, ref, s, r, g = key
        conjugate = fields[n, a, amp, ref, -s, -r, g].copy()
        conjugate[:, :, 0] = conjugate[:, :, 0].conj()
        method.symmetry = max(method.symmetry, np.max(abs(conjugate-data)))
        other = fields[n, a, amp, ref, s, -r, g]
        full = [length(diff[:, 1]) for diff in data-other]
        intensity = fd.size2(data[:, 0, 1])-fd.size2(other[:, 0, 1])
        dist = [length(row[fd.L]) for row in intensity]
        _, curve, slope = measurement(data[2, 0, 1], 0)
        plus = normalized(PAIR+(1, 1, g))
        minus = normalized(PAIR+(1, -1, g))
        profile = normalized(key)
        # Distances to the two unit templates recover the projection.
        score = (length(profile-minus)**2-length(profile-plus)**2)/(2*length(plus-minus))
        rows[key] = (*full, *dist, curve, slope, score, *reverse[key], *reverse[key[:-1]])
    if details:
        print(cells, "drift", method.drift, "edge", method.boundary,
              "sign", method.symmetry, flush=True)
    assert method.drift < 1e-5 and method.boundary < 1e-7 and method.symmetry < 1e-8
    assert len(rows) == 64 and len(controls) == 354
    return rows, controls


def decisions(row):
    if len(row) == 3:
        _, c, s = row
        return c <= .067, s <= .065
    c, s, proj, det, fwd, both, first = row[6:]
    return (c <= .067, s <= .065, proj >= 0, *(x > .001 for x in row[:6]),
            det < 1e-5, det > .001, fwd > .001, both < 1e-5, first < 1e-5)


def compare(name, header, keys, low, high, details):
    refinement = cross = 0.
    with (HERE/name).open(newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        for key, item in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, item[:keys])) == key
            saved = [int(x)*1e-7 for x in item[keys:]]
            assert decisions(high[key]) == decisions(low[key]), key
            for a, b, c in zip(high[key], low[key], saved, strict=True):
                refinement = max(refinement, abs(a-b))
                cross = max(cross, abs(a-c))
            assert decisions(high[key]) == decisions(saved), (key, high[key], saved)
    if details:
        print(name, "refinement", refinement, "cross", cross)
    assert max(refinement, cross) < 1e-5, (name, refinement, cross)


def summarize(rows, controls):
    for g in (0, 2):
        group = [(k, v) for k, v in rows.items() if k[-1] == g]
        print(g, "min distances", [min(v[i] for k, v in group) for i in range(6)])
        print("return ranges", [(min(v[i] for k, v in group), max(v[i] for k, v in group))
                                for i in range(9, 13)])
        print("curve, slope, held projection",
              [sum(decisions(v)[i] == (k[4] == k[5]) for k, v in group
                   if i != 2 or k[:4] != PAIR) for i in range(3)])
    print("slope all offsets",
          sum((v[-1] <= .065) == (k[5] == k[6]) for k, v in controls.items() if k[0] == 0))
    delta = [controls[(1, *PAIR, 1, 1, q, 0, 0)][0]-controls[(1, *PAIR, 1, -1, q, 0, 0)][0]
             for q in range(48, 81)]
    print("sign changes left q", [48+i for i in range(32) if delta[i]*delta[i+1] < 0])
    print("differences q=64,80", delta[16], delta[-1])


def verify(details):
    low, small = simulate(16, 128, details)
    high, large = simulate(24, 256, details)
    compare("tests.csv", "den a signal reference sigma rho g d16 d18 d20 j16 j18 j20 "
            "curve slope projection detector forward both launch", 7, low, high, details)
    compare("controls.csv", "mode den a signal reference sigma rho q j i center curve slope",
            10, small, large, details)
    if details:
        summarize(high, large)
    print("565 verified 64 paired measurements and 354 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
