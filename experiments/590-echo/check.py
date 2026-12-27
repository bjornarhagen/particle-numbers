"""Independent normalized-displacement calculation, including a=0."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay587.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"587-cascade"/"check.py"
SPEC = spec_from_file_location("replay587", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)


class Replay(base.Replay):
    def prepare(self, key):
        mode, amp, middle = key
        self.amplitude = amp/100
        self.edge = abs(self.x) >= 86
        self.reader = 64*self.cells
        assert self.x[self.reader] == -32
        self.masks, self.slopes = [], []
        for x0, value in zip((0, -16, -32), (mode in (0, 2), middle, mode in (0, 1))):
            f, df = base.fd.shape(2*(self.x-x0))
            self.masks.append(.75*value*f)
            self.slopes.append(1.5*value*df)
        y = np.zeros((3, len(self.x)))
        p = np.zeros_like(y)
        wave, slope = base.fd.shape(2*self.x)
        y[0] = wave*np.cos(2*self.x)
        p[0] = (4*slope*np.cos(2*self.x)-6*wave*np.sin(2*self.x))/np.sqrt(6)
        return y, p

    def field(self, y, unused):
        # U_i/a = -z_i (2+a z_i). This also defines the linearized
        # limit at zero, without subtraction or division by a.
        displacement = self.amplitude*y
        u, v, w = y*(2+displacement)
        g, h, r = self.masks
        rhs = self.laplace(y)
        rhs[0] += (1+displacement[0])*(g*v+r*w-u)
        rhs[1] += (1+displacement[1])*(g*u+h*w-v)
        rhs[2] += (1+displacement[2])*(r*u+h*v-w)
        return rhs

    def trial(self, key):
        y, p = self.prepare(key)
        forces = np.empty(1281)
        record = np.empty(641)
        drift = balance = 0.
        g, h, r = self.masks
        dg, dh, dr = self.slopes
        for half in range(1281):
            if half:
                self.advance(y, p, None, Fraction(1, 2))
            u, v, w = y*(2+self.amplitude*y)
            forces[half] = np.sum(v*(dg*u+dh*w)+dr*w*u)/(2*self.cells)
            if half % 2:
                continue
            t = half//2
            record[t] = y[0, self.reader]
            if 224 <= t <= 352 or t % 8 == 0:
                self.data[key+(t,)] = (record[t], p[0, self.reader])
            if t % 8:
                continue
            kinetic = np.sum(p*p-y*self.laplace(y))/2
            potential = (u*u+v*v+w*w)/4-(v*(g*u+h*w)+r*w*u)/2
            energy = (kinetic+np.sum(potential))/self.cells
            momentum = -np.sum(self.gradient(y)*p)/self.cells
            if t == 0:
                e0, p0 = energy, momentum
            drift = max(drift, abs(energy-e0)/e0)
            original = momentum-p0-base.weights(t, 1)@forces[:half+1:2]
            residual = momentum-p0-(base.weights(half, 1)@forces[:half+1])/2
            scale = self.amplitude**2 if self.amplitude else 1.
            self.planned = max(self.planned, abs(original)*scale)
            balance = max(balance, abs(residual)*scale)
            self.boundary = max(self.boundary, np.max(abs(y[:, self.edge])),
                                np.max(abs(p[:, self.edge])))
        self.summary[key] = record, drift, balance

    def simulate(self, details):
        self.planned = 0.
        for m in (0, 1, -1):
            for amp in (0, 6, -6, 12, -12):
                self.trial((0, amp, m))
        for mode in (1, 2, 3):
            self.trial((mode, 12, 0))
            if mode != 3:
                self.trial((mode, 12, 1))
        controls, diffs = {}, {}
        for (mode, amp, m), (profile, drift, balance) in self.summary.items():
            gap = profile-self.summary[mode, amp, 0][0]
            diffs[mode, amp, m] = gap
            peak = max(range(225, 352), key=lambda t: abs(gap[t])) if m else 0
            pre = np.max(abs(gap[:225]))
            late = np.max(abs(gap[352:]))
            controls[mode, amp, m] = pre, abs(gap[peak]), late, peak, gap[peak], drift, balance
        maximum = np.max([v[-2:] for v in controls.values()], axis=0)
        if details:
            print(self.cells, "energy and momentum", maximum, "edge", self.boundary,
                  "original impulse error at 1/8", self.planned)
            gate = slice(225, 352)
            local = self.summary[1, 12, 0][0]-self.summary[3, 12, 0][0]
            linear = diffs[0, 0, -1]+diffs[0, 0, 1]
            print("local", np.max(abs(local[gate])), "linear sum early and late",
                  np.max(abs(linear[gate])), np.max(abs(linear[352:])))
            for m in (1, -1):
                for amp in (12, 6):
                    avg = (diffs[0, amp, m]+diffs[0, -amp, m])/2
                    print("middle", m, "amp", amp, "central error",
                          np.max(abs(avg[gate]-diffs[0, 0, m][gate])), flush=True)
        assert self.boundary < 1e-7 and max(maximum) < 1e-5
        assert len(self.data) == 3860 and len(controls) == 20
        return self.data, controls


def compare(name, labels, count, low, high, details):
    change = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ("mode amp m "+labels).split()
        for key, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:count])) == key
            for j, (x, y, v) in enumerate(zip(low[key], high[key], row[count:], strict=True)):
                if count == 3 and j == 3:
                    if max(low[key][1], high[key][1], int(row[4])*1e-10) > 1e-6:
                        assert x == y == int(v)
                else:
                    change = max(change, abs(x-y)/max(1., abs(y)))
                    cross = max(cross, abs(y-int(v)*1e-10)/max(1., abs(y)))
    if details:
        print(name, "refinement", change, "cross", cross)
    assert max(change, cross) < 1e-5


def verify(details):
    low, first = Replay(16, 192).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "t8 Z velocity", 4, low, high, details)
    compare("controls.csv", "before first later time8 peak energy impulse",
            3, first, second, details)
    print("590 verified 3860 observations and 20 feedback comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
