"""Independent scaled three-field propagation with centered differences."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay565.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"565-release"/"check.py"
SPEC = spec_from_file_location("replay565", SOURCE)
old = module_from_spec(SPEC)
SPEC.loader.exec_module(old)
fd = old.fd
TIMES = (15, 20, 23, 26, 30, 33, 36)
BASE = (0, 28, -4, 65, 72)
X = np.arange(-64., 64., .125)
MID = 336
Y = slice(MID-64, MID+65)


def length(y):
    return np.sqrt(np.vdot(y, y).real/8)


def integrate(total, left, stride, blank):
    def area(samples):
        power = samples[::stride]
        return (sum(power[:-1])+sum(power[1:]))*stride/128
    value = area(total)
    return value, (0 if blank else area(left)/value)


class Replay(old.Replay):
    def __init__(self, cells, rate):
        super().__init__(cells, rate)
        self.x = np.arange(-64*cells, 64*cells)/cells
        self.edge = abs(self.x) >= 56
        self.summary = {}
        self.blank = 0.
        assert X[MID] == -22
        assert np.array_equal(self.x[::self.sample], X)

    def prepare(self, key):
        mode, n, a, amp, ref, s, r = key
        self.b = 1/n
        y, p = fd.incident(self.x, 3, 1.)
        u, du = fd.shape(self.x+9-a/8)
        v, dv = fd.shape(self.x-9)
        phi = (amp*s*u+ref*r*v)/100
        y[0] = np.cos(phi)+1j*np.sin(phi)
        p[0] = 1j*y[0]*(ref*r*dv-amp*s*du)/100
        if mode == 3:
            y[1] = p[1] = 0
        self.g = (mode != 1)*2*fd.shape(self.x)[0]
        self.h = (mode != 2)*2*fd.shape(self.x+22)[0]
        assert np.max(abs(self.g*self.h)) == 0
        return np.vstack((y, np.ones_like(self.x))), np.vstack((p, np.zeros_like(self.x)))

    def field(self, y, unused):
        a = self.laplace(y)
        u, w, c = fd.size2(y)
        v = w*self.b**2
        a[0] += (1-u-self.g*v)*y[0]
        a[1] -= (self.g*(u-1)+self.h*(c-1)+1+16*v)*y[1]
        a[2] += (1-c-self.h*v)*y[2]
        return a

    def energy(self, y, p, background=1):
        z = y.copy()
        z[0] -= 1
        z[2] -= background
        kinetic = fd.size2(p)-(z.conj()*self.laplace(z)).real
        kinetic[1] *= self.b**2
        u, w, c = fd.size2(y)
        v = self.b**2*w
        potential = ((u-1)**2+(c-1)**2)/4 + v/2 + 4*v*v
        potential += (self.g*(u-1)+self.h*(c-1))*v/2
        return (np.sum(kinetic)/2+np.sum(potential))/self.cells

    def monitor(self, y, p, initial, background=1):
        self.drift = max(self.drift, abs(self.energy(y, p, background)/initial-1))
        edge = y[:, self.edge]
        edge[0] -= 1
        edge[2] -= background
        self.boundary = max(self.boundary, np.max(abs(edge)), np.max(abs(p[:, self.edge])))

    def trial(self, key):
        y, p = self.prepare(key)
        initial = self.energy(y, p)
        total, left = [], []
        early = center = 0.
        for k in range(36*8+1):
            if k:
                self.advance(y, p, None, 1)
            image = (1-fd.size2(y[2, ::self.sample]))/self.b**2
            energy = image[Y]**2
            total.append(np.sum(energy))
            left.append(np.sum(energy[:64])+.5*energy[64])
            if key[0] >= 2:
                self.blank = max(self.blank, np.max(abs(image)))
            if k/8 <= 15:
                early = max(early, np.max(abs(image)))
            if k/8 <= 23:
                center = max(center, abs(image[MID]))
            if k % 8 == 0:
                self.monitor(y, p, initial)
                if k//8 in TIMES:
                    record = np.stack((y[:, ::self.sample], p[:, ::self.sample]))
                    self.data[key+(k//8,)] = record, image, self.h[::self.sample]
        value, ratio = integrate(total, left, 2, key[0] >= 2)
        fine = integrate(total, left, 1, key[0] >= 2)[1]
        self.summary[key] = (value, ratio, fine, early, center)

    def simulate(self, details):
        for s, r in product((-1, 1), repeat=2):
            for n, a, first in product((28, 56), (-4, 4), (65, 72)):
                self.trial((0, n, a, first, 137-first, s, r))
            for case in (1, 2, 3):
                self.trial((case, 28, -4, 65, 72, s, r))
        tests, controls = {}, {}
        for key, (frame, image, h) in self.data.items():
            s, r, t = key[5:]
            other, paired, _ = self.data[key[:6]+(-r, t)]
            mirror = self.data[key[:5]+(-s, -r, t)][0].copy()
            mirror[:, 0] = mirror[:, 0].conj()
            self.symmetry = max(self.symmetry, np.max(abs(frame-mirror)))
            v = frame[0, 1]
            gap = length((v-other[0, 1])[(X > -14) & (X < -8)])
            difference = length((image-paired)[Y])
            if key[0]:
                self.blank = max(self.blank, difference)
            tests[key] = (gap, length(v[abs(X) <= 8]), length(v[Y]), image[MID],
                          difference, length(h[Y]*fd.size2(v[Y])))
        a, b = [self.summary[BASE+(1, r)][1] for r in (1, -1)]
        for key, (value, frac, finer, early, center) in self.summary.items():
            decision = 1 if (frac-(a+b)/2)*(a-b) >= 0 else -1
            controls[key] = (value, frac, finer, 0 if key[0] else decision, early, center)
        if details:
            print(self.cells, "drift", self.drift, "edge", self.boundary, "sign", self.symmetry,
                  "control", self.blank, "early", max(v[4] for v in controls.values()),
                  max(v[5] for v in controls.values()), flush=True)
        assert self.drift < 1e-5 and max(self.boundary, self.symmetry, self.blank) < 1e-7
        assert len(tests) == 308 and len(controls) == 44
        return tests, controls


def compare(name, header, n, low, high, details):
    fields = "mode den a signal reference sigma rho "+header
    refinement = cross = 0.
    with (HERE/name).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == fields.split()
        for key, row in zip(sorted(high), rows, strict=True):
            assert tuple(map(int, row[:n])) == key
            for i, (a, b, entry) in enumerate(zip(low[key], high[key], row[n:], strict=True)):
                recorded = int(entry) if n == 7 and i == 3 else int(entry)*1e-8
                scale = max(1, abs(b))
                refinement = max(refinement, abs(a-b)/scale)
                cross = max(cross, abs(b-recorded)/scale)
                if n == 8 and not key[0]:
                    if (key[-1] == 20 and i == 0) or (key[-1] in (30, 36) and i == 4):
                        assert (a > .001) == (b > .001) == (recorded > .001)
    if details:
        print(name, "max refinement", refinement, "cross", cross)
    assert max(refinement, cross) < 1e-5


def verify(details):
    low, first = Replay(16, 128).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "t gap source receiver center distance drive",
            8, low, high, details)
    compare("controls.csv", "total R finer answer early early_center",
            7, first, second, details)
    if details:
        held = [(k, v) for k, v in second.items() if k[0] == 0 and k[:5] != BASE]
        print("correct", sum(k[5]*k[6] == v[3] for k, v in held), "of", len(held))
        print("quadrature", max(abs(v[1]-v[2]) for v in second.values()))
        print("min gap20, I30, I36",
              [min(v[i] for k, v in high.items() if k[-1] == t and k[0] == 0)
               for t, i in ((20, 0), (30, 4), (36, 4))])
    print("570 verified 308 sampled frames and 44 integrated readouts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
