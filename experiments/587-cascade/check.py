"""Independent real-component RK4 replay with scaled receiver displacements."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay570.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"570-corridor"/"check.py"
SPEC = spec_from_file_location("replay570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)
fd = line.fd
CAL = (20, 0, 66, 71)


def weights(count, step):
    # Simpson rule, count equal time intervals at rate 8.
    w = np.zeros(count+1)
    if count:
        assert count % (2*step) == 0
        w[::step] = 2
        w[step::2*step] = 4
        w[0] = w[-1] = 1
    return w*(step/24)


def readings(fields):
    return np.array([weights(len(row)-1, 1)@np.sum(row**2, axis=1)/8 for row in fields])


class Replay(line.Replay):
    def __init__(self, cells, rate):
        super().__init__(cells, rate)
        self.x = np.arange(-96*cells, 96*cells)/cells
        self.edge = abs(self.x) >= 94
        self.window, grad = fd.shape((self.x+38)/3)
        self.dwindow = grad/3
        self.checks = np.zeros(2)
        self.coarse_time = np.zeros(2)

    def prepare(self, key):
        mode, den, a, signal, ref, rho = key
        y, p = super().prepare((0, den, a, signal, ref, 1, rho))
        self.b2 = self.b**2
        self.b4 = self.b2**2
        self.m = np.array([1, 1, self.b2, self.b2, self.b4, self.b4, self.b4])[:, None]
        # u, v/b in real and imaginary parts. The last three rows
        # evolve the real receiver displacements (C-1)/b² etc.
        state = np.zeros((7, len(self.x)))
        speed = np.zeros_like(state)
        for i in (0, 1):
            state[2*i], state[2*i+1] = y[i].real, y[i].imag
            speed[2*i], speed[2*i+1] = p[i].real, p[i].imag
        strength = .5 if mode == 5 else .75
        values = [2., 2., strength, strength]
        if 1 <= mode <= 4:
            values[mode-1] = 0.
        masks, slopes = [], []
        for center, width, value in zip((0, -22, -38, -52), (8, 8, 6, 6), values):
            f, df = fd.shape((self.x-center)*8/width)
            masks.append(f*value)
            slopes.append(df*value*8/width)
        self.g, self.h, self.r, self.s = masks
        self.slopes = slopes
        return state, speed

    def field(self, y, unused):
        lap = self.laplace(y)
        u, v, w, z, c, d, e = y
        a = 1-u*u-v*v
        b = w*w+z*z
        i = -c*(2+self.b2*c)
        j = -d*(2+self.b2*d)
        k = -e*(2+self.b2*e)
        lap[:2] += (a-self.g*self.b2*b)*y[:2]
        lap[2:4] += (self.g*a-1+self.b2*(self.h*i-16*b))*y[2:4]
        lap[4] += (i-self.h*b-self.r*j)*(1+self.b2*c)
        lap[5] += (j-self.r*i-self.s*k)*(1+self.b2*d)
        lap[6] += (k-self.s*j)*(1+self.b2*e)
        return lap

    def gradient(self, y):
        grad = np.zeros_like(y)
        n = len(self.x)
        z = np.concatenate((y[:, -6:], y, y[:, :6]), axis=1)
        for j, a in enumerate(self.weights, 1):
            grad += (a*j/(2*self.cells))*(z[:, 6+j:n+6+j]-z[:, 6-j:n+6-j])
        return grad

    def observe(self, y, p):
        deriv = self.gradient(y)
        momentum = -np.sum(self.m*p*deriv, axis=0)
        kinetic = self.m*(p*p+deriv*deriv)/2
        a = 1-y[0]**2-y[1]**2
        b = self.b2*(y[2]**2+y[3]**2)
        c, d, e = -self.b2*y[4:]*(2+self.b2*y[4:])
        free = np.array([kinetic[0]+kinetic[1]+a*a/4, kinetic[2]+kinetic[3]+b/2+4*b*b,
                         kinetic[4]+c*c/4, kinetic[5]+d*d/4, kinetic[6]+e*e/4])
        link = -((self.g*a+self.h*c)*b+d*(self.r*c+self.s*e))/2
        g, h, r, s = self.slopes
        force = ((g*a+h*c)*b+d*(r*c+s*e))/2
        local = self.window@(free.sum(axis=0)+link)
        data = np.array([*free.sum(axis=1), link.sum(), momentum.sum(), local])
        rates = np.array([force.sum(), self.dwindow@momentum])
        return data/self.cells, rates/self.cells

    def trial(self, key):
        y, p = self.prepare(key)
        mode = key[0]
        rates = np.zeros((609, 2))
        samples = [np.zeros((609, 2*half+1)) for half in (64, 48, 48)]
        early = center = blocked = 0.
        for tick in range(609):
            if tick:
                self.advance(y, p, None, 1)
            data, rates[tick] = self.observe(y, p)
            if tick == 0:
                initial = data
            self.drift = max(self.drift, abs(sum(data[:6])/sum(initial[:6])-1))
            if tick in (0, 160, 288, 384, 480, 608):
                delta = weights(tick, 1)@rates[:tick+1]
                coarse = weights(tick, 2)@rates[:tick+1]
                self.coarse_time = np.maximum(self.coarse_time, abs(delta-coarse))
                self.checks = np.maximum(self.checks, abs(data[6:]-initial[6:]-delta))
                self.data[key+(tick//8,)] = (*data[:7], delta[0], data[7], delta[1])
            far = y[:, self.edge]
            far[0] -= 1
            self.boundary = max(self.boundary, np.max(abs(far)), np.max(abs(p[:, self.edge])))
            z = y[4:, ::self.sample]
            deficit = -z*(2+self.b2*z)
            for i, (distance, half) in enumerate(((22, 64), (38, 48), (52, 48))):
                mid = 8*(96-distance)
                samples[i][tick] = deficit[i, mid-half:mid+half+1]
                if tick <= 8*(1+distance)-half:
                    early = max(early, np.max(abs(deficit[i])))
                if tick <= 8*(1+distance):
                    center = max(center, abs(deficit[i, mid]))
            if 2 <= mode <= 4:
                blocked = max(blocked, np.max(abs(deficit[mode-2:])))
        self.summary[key] = readings(samples), samples, (early, center, blocked)

    def simulate(self, details):
        for mode in range(6):
            settings = [CAL]
            if mode == 0:
                settings.extend([(20, 3, 71, 66), (28, 0, 66, 71)])
            for case in settings:
                for r in ((1,) if mode in (2, 3, 4) else (1, -1)):
                    self.trial((mode, *case, r))
        controls = {}
        hi, lo = [self.summary[(0, *CAL, r)][0] for r in (1, -1)]
        decision = (hi+lo)/2
        for key, (a, fields, limits) in self.summary.items():
            score = (a-decision)*(hi-lo)
            choice = np.where(score >= 0, 1, -1)
            if 1 <= key[0] <= 4:
                choice[:] = 0
            j = np.zeros(3)
            other = key[:-1]+(-key[-1],)
            if other in self.summary:
                diff = list(map(np.subtract, fields, self.summary[other][1]))
                j = np.sqrt(readings(diff))
                if key[0] == 1:
                    self.blank = max(self.blank, max(np.max(abs(x)) for x in diff))
            controls[key] = (*a, *j, *choice, *limits)
        timing = np.max([row[-3:] for row in controls.values()], axis=0)
        if details:
            print(self.cells, "drift", self.drift, "edge", self.boundary,
                  "balances", self.checks, "quadrature", self.coarse_time, "block", self.blank,
                  "limits", timing, flush=True)
        assert self.boundary < 1e-7
        assert max(self.drift, self.blank, *self.checks, *timing) < 1e-5
        assert len(self.data) == 78 and len(controls) == 13
        return self.data, controls


def compare(name, columns, width, low, high, details):
    change = saved = 0.
    labels = "mode den a signal reference rho "+columns
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == labels.split()
        for k, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:width])) == k
            for j, (a, b, raw) in enumerate(zip(low[k], high[k], row[width:], strict=True)):
                if width == 6 and j in (6, 7, 8):
                    assert a == b == int(raw)
                else:
                    scale = max(1., abs(b))
                    change = max(change, abs(a-b)/scale)
                    saved = max(saved, abs(int(raw)*1e-10-b)/scale)
    if details:
        print(name, "refinement", change, "cross", saved)
    assert max(change, saved) < 1e-5


def verify(details):
    low, first = Replay(8, 96).simulate(details)
    high, second = Replay(16, 128).simulate(details)
    compare("tests.csv", "t u v C D E links P impulse local flux", 7, low, high, details)
    compare("controls.csv", "AC AD AE JC JD JE ansC ansD ansE early center blocked",
            6, first, second, details)
    print("587 verified 78 ledgers and 13 simultaneous five-wave launches")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
