"""Independent finite-difference propagation and two-sided spectral accounting."""

import argparse
import csv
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
STOPS = (36, 48, 60, 76, 96, 116, 136)
DEN = (20, 20, 28, 20, 0)


def spectrum(samples):
    n = len(samples)
    coeff = np.fft.fft(samples.T)/n
    power = np.sum(base.fd.size2(coeff), axis=0)*n/64
    low = abs(np.fft.fftfreq(n))*16*np.pi <= np.sqrt(2)
    energy = np.sum(samples*samples)/64
    assert abs(power.sum()-energy) < 1e-8*max(1., energy)
    return power[low].sum(), power[~low].sum()


def local(base_reading, signals, stage, case):
    x, y = base_reading[stage]
    tick = max(range(1, 1088), key=lambda t: abs(x[t]-y[t]))
    mid = (x[tick]+y[tick])/2
    direction = np.sign(x[tick]-y[tick])
    first, second = signals[stage]
    data = np.array([first, second])
    signed = direction*(data[:, tick]-mid)
    out = [1 if value >= 0 else -1 for value in signed]
    margin = []
    for sign, reading in zip((1, -1), data):
        window = reading[tick-1:tick+2]
        nominal = (window-mid)*sign*direction
        margin.append(np.min(nominal-.02*abs(window)))
    b2 = 1/DEN[case]**2 if case != 4 else 0.
    error = b2*abs(first-second)/2
    times = [t for t, eps in enumerate(error) if eps > 1e-6]
    left, right = (times[0], times[-1]) if times else (-1, -1)
    return tick, first[tick], second[tick], *out, *margin, left, right, len(times), sum(error > 1e-5)


class Replay(base.Replay):
    def __init__(self, cells, rate):
        super().__init__(cells, rate)
        self.x = np.arange(-160*cells, 160*cells)/cells
        self.edge = abs(self.x) >= 155
        self.sites = {}

    def prepare(self, case, rho):
        params = (3, 71, 66) if case == 3 else (0, 66, 71)
        y, p = super().prepare((0, DEN[case] or 1, *params, rho))
        strength = 0. if case == 0 else .75
        self.l = strength*base.fd.shape((self.x+66)*8/6)[0]
        self.m = strength*base.fd.shape((self.x+80)*8/6)[0]
        if case == 4:
            self.b2 = self.b4 = 0.
        extra = np.zeros((2, len(self.x)))
        return np.vstack((y, extra)), np.vstack((p, extra))

    def field(self, y, unused):
        # Expand each component separately. All five receiver
        # displacements and the scaled W are regular in b².
        lap = self.laplace(y)
        u, v, w, z, c, d, e, f, g = y
        a = 1-u*u-v*v
        b = w*w+z*z
        i = -c*(2+self.b2*c)
        j = -d*(2+self.b2*d)
        k = -e*(2+self.b2*e)
        l = -f*(2+self.b2*f)
        m = -g*(2+self.b2*g)
        lap[:2] += (a-self.g*self.b2*b)*y[:2]
        lap[2:4] += (self.g*a-1+self.b2*(self.h*i-16*b))*y[2:4]
        lap[4] += (i-self.h*b-self.r*j)*(1+self.b2*c)
        lap[5] += (j-self.r*i-self.s*k)*(1+self.b2*d)
        lap[6] += (k-self.s*j-self.l*l)*(1+self.b2*e)
        lap[7] += (l-self.l*k-self.m*m)*(1+self.b2*f)
        lap[8] += (m-self.m*l)*(1+self.b2*g)
        return lap

    def energy(self, y, p):
        shift = y.copy()
        shift[0] -= 1
        kinetic = (p*p-shift*self.laplace(shift))/2
        u = 1-y[0]**2-y[1]**2
        v = y[2]**2+y[3]**2
        c, d, e, f, g = -y[4:]*(2+self.b2*y[4:])
        free = np.sum(kinetic[4:]+.25*np.array([c, d, e, f, g])**2, axis=1)/self.cells
        links = self.h*v*c+self.r*c*d+self.s*d*e+self.l*e*f+self.m*f*g
        incoming = kinetic[:2].sum(axis=0)+u*u/4
        carrier = kinetic[2:4].sum(axis=0)+v*(.5+4*self.b2*v-.5*u*self.g)
        rest = np.sum(incoming+self.b2*carrier-.5*self.b4*links)/self.cells
        return rest+self.b4*sum(free), free

    def trial(self, case, rho):
        y, p = self.prepare(case, rho)
        positions = (22, 38, 52, 66, 80)
        index = [slice(8*(160-x-r), 8*(160-x+r)+1)
                 for x, r in zip(positions, (8, 6, 6, 6, 6))]
        traces = [[] for _ in positions]
        energies = {}
        for tick in range(1089):
            if tick:
                self.advance(y, p, None, 1)
            for i, idx in enumerate(index):
                z = y[i+4, ::self.sample][idx]
                traces[i].append(-2*z-self.b2*z*z)
            if tick % 8 == 0:
                total, free = self.energy(y, p)
                if not tick:
                    start = total
                self.drift = max(self.drift, abs(total-start)/start)
                edge = y[:, self.edge]
                edge[0] -= 1
                self.boundary = max(self.boundary, np.max(abs(edge)), np.max(abs(p[:, self.edge])))
                if tick//8 in STOPS:
                    energies[tick//8] = free
        return [np.array(row) for row in traces], energies

    def paired(self, case):
        left, energy_minus = self.trial(case, -1)
        right, energy_plus = self.trial(case, 1)
        centers = []
        for i in range(5):
            positive, negative = right[i], left[i]
            column = 64 if i == 0 else 48
            centers.append((positive[:, column].copy(), negative[:, column].copy()))
            delta = np.sum((positive-negative)**2, axis=1)/8
            for rho, state, energy in ((1, positive, energy_plus), (-1, negative, energy_minus)):
                activity = np.sum(state**2, axis=1)/8
                for t in STOPS:
                    end = 8*t
                    weights = base.weights(end, 1)
                    tail = base.weights(96, 1)
                    window = slice(end-96, end+1)
                    self.data[case, rho, i, t] = (
                        weights@activity[:end+1], np.sqrt(weights@delta[:end+1]),
                        tail@activity[window], np.sqrt(tail@delta[window]),
                        *spectrum(state[:end]), energy[t][i])
        self.sites[case] = centers

    def simulate(self, details):
        for case in range(5):
            self.paired(case)
            if details:
                print("cells", self.cells, "completed", case, "drift", self.drift,
                      "edge", self.boundary, flush=True)
        controls = {(i, j): local(self.sites[1], self.sites[i], j, i)
                    for i in range(5) for j in range(5)}
        path = HERE/"587-controls.csv"
        if not path.exists():
            path = HERE.parent/"587-cascade"/"controls.csv"
        with path.open(newline="") as stream:
            saved = [row for row in csv.DictReader(stream)
                     if row["mode"] == row["a"] == "0" and row["den"] == "20"]
        assert len(saved) == 2
        for row in saved:
            for j, field in enumerate("CDE"):
                a, contrast = self.data[0, int(row["rho"]), j, 76][:2]
                assert abs(int(row["A"+field])*1e-10-a) < 1e-5
                assert abs(int(row["J"+field])*1e-10-contrast) < 1e-5
        assert self.drift < 1e-5 and self.boundary < 1e-7
        assert len(self.data) == 350 and len(controls) == 25
        return self.data, controls


def compare(name, header, keys, real, low, high, details):
    change = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for k, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:keys])) == k
            for j, (x, y, raw) in enumerate(zip(low[k], high[k], row[keys:], strict=True)):
                if j in real:
                    change = max(change, abs(x-y)/max(1., abs(y)))
                    cross = max(cross, abs(y-int(raw)*1e-10)/max(1., abs(y)))
                else:
                    assert x == y == int(raw), (k, j, x, y, raw)
    if details:
        print(name, "refinement", change, "cross", cross)
    assert max(change, cross) < 1e-5


def verify(details):
    low, first = Replay(8, 96).simulate(details)
    high, second = Replay(16, 128).simulate(details)
    compare("tests.csv", "case rho j T A J recent contrast low high energy",
            4, range(7), low, high, details)
    compare("controls.csv", "case j t8 plus minus ansPlus ansMinus marginPlus marginMinus "
            "first last count count10", 2, (1, 2, 5, 6), first, second, details)
    print("593 verified 350 space-time measurements and 25 local reader tests")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
