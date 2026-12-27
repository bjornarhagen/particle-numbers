"""Separate real fields, order-twelve differences, sixth-order symplectic steps."""

import argparse
import csv
from collections import Counter
from itertools import product
from math import factorial, pi
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
HEADER = ("mode r theta s phase delay4 amp100 time2 D M train0 on1 off1 train1 "
          "stored reset probe0 on2 off2 probe1 observer kick transfer").split()


def read(name):
    data = {}
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == HEADER
        for line in reader:
            row = tuple(map(int, line))
            key = row[:8]
            assert key not in data and len(row) == len(HEADER)
            data[key] = np.array(row[8:])/10**12
    return data


def labels():
    signs = [-1, 1]
    tests = list(product([0], signs, signs, signs, [0, 1, 3],
                         [1, 2, 4, 6, 8, 12, 16], [18, 25], [1, 2, 4]))
    controls = [(mode, r, r, s, phase, d, 25, t)
                for mode, r, s, phase, d, t in
                product(range(1, 6), signs, signs, [0, 1], [2, 4], [1, 4])]
    return tests, controls


def composition():
    weights = [1.]
    for power in (3, 5):
        h = 1/(2-2**(1/power))
        weights = [a*b for a in (h, 1-2*h, h) for b in weights]
    return weights


class Replay:
    def __init__(self, cells, rate):
        self.period = cells
        self.rate = rate
        self.steps = [a/rate for a in composition()]
        self.x = np.linspace(-3., 3., cells, endpoint=False)
        self.angle = pi*self.x/3
        # Derivatives for row vectors. Build the centered interpolation stencils.
        unit = np.eye(cells)
        first, second = np.zeros_like(unit), np.zeros_like(unit)
        for n in range(1, 7):
            w = (-1)**(n+1)*factorial(6)**2/(factorial(6+n)*factorial(6-n))
            plus, minus = np.roll(unit, n, axis=0), np.roll(unit, -n, axis=0)
            h = 6*n/cells
            first += (w/h)*(plus-minus)
            second += (2*w/h**2)*(plus+minus-2*unit)
        self.dx, self.dxx = first, second
        self.worst = np.zeros(2)

    def advance(self, y, velocity, coupling, count):
        for _ in range(count):
            for step in self.steps:
                y += (step/2)*velocity
                acc = y@self.dxx
                c = y[:, 0]
                if y.shape[1] == 1:
                    acc[:, 0] += c-c**3
                else:
                    real, imag = y[:, 1], y[:, 2]
                    mass = c*c
                    signal = real*real+imag*imag
                    acc[:, 0] += (1-mass-2*coupling*signal)*c
                    f = 1-16*signal-2*coupling*mass
                    acc[:, 1] += f*real
                    acc[:, 2] += f*imag
                velocity += step*acc
                y += (step/2)*velocity

    def audit(self, dc, dp):
        self.worst = np.maximum(self.worst, [abs(dc).max(), abs(dp).max()])

    def energy(self, y, v):
        c2 = y[:, 0]**2
        quadratic = (v*v-y*(y@self.dxx)).mean(axis=2)/2
        p = -(v*(y@self.dx)).mean(axis=2)
        observer = quadratic[:, 0]+.25*((c2-1)**2).mean(axis=1)
        if y.shape[1] == 1:
            return observer, p[:, 0]
        i = y[:, 1]**2+y[:, 2]**2
        source = quadratic[:, 1]+quadratic[:, 2]+4*((i-1/16)**2).mean(axis=1)
        return observer, p[:, 0], source, p.sum(axis=1), (c2*i).mean(axis=1)

    def first(self, settings):
        mode, direction, phase = np.array(settings).T[:, :, None]
        y = np.ones((len(settings), 3, self.period))
        angle = self.angle*direction
        angle2 = self.angle*np.where(mode == 4, 0, 2)+phase*pi/3
        amplitude = np.where(mode == 3, 0., 1/8)
        y[:, 1] = np.cos(angle)/4+amplitude*np.cos(angle2)
        y[:, 2] = np.sin(angle)/4+amplitude*np.sin(angle2)
        vel = np.zeros_like(y)
        g = (mode != 1).astype(float)
        _, _, e0, _, work = self.energy(y, vel)
        on = g[:, 0]*work
        self.advance(y, vel, g, self.rate//8)
        store, mom, e1, p1, work = self.energy(y, vel)
        off = -g[:, 0]*work
        self.audit(e0+on+off-e1-store, p1)
        y, vel = y[:, :1].copy(), vel[:, :1].copy()
        archive = {}
        old = 0
        for stamp in [1, 2, 4, 6, 8, 12, 16]:
            self.advance(y, vel, None, (stamp-old)*self.rate//4)
            old = stamp
            hold, motion = self.energy(y, vel)
            self.audit(hold-store, motion-mom)
            for i, (m, r, a) in enumerate(settings):
                ledger = (e0[i], on[i], off[i], e1[i], hold[i],
                          -hold[i] if m == 2 else 0.)
                archive[m, r, a, stamp] = (y[i, 0].copy(), vel[i, 0].copy(), ledger)
        return archive

    def replay(self, trials, controls, details):
        groups = sorted(set(key[:-1] for key in trials+controls))
        settings = sorted(set((q[0], q[1], q[4]) for q in groups))
        bank = self.first(settings)
        count = len(groups)
        y = np.zeros((count, 3, self.period))
        vel = np.zeros_like(y)
        coupling = np.ones((count, 1))
        training = []
        for i, (mode, r, theta, s, phase, delay, a100) in enumerate(groups):
            stored, rate, ledger = bank[mode, r, phase, delay]
            training.append(ledger)
            if mode == 2:
                y[i, 0] = 1.
            else:
                y[i, 0], vel[i, 0] = stored, rate
            if mode == 5:
                coupling[i] = 0.
            angle = theta*self.angle+pi/7
            a = a100*.01
            y[i, 1], y[i, 2] = a*np.cos(angle), a*np.sin(angle)
            frequency = s*np.sqrt(1+pi*pi/9+16*a*a)
            vel[i, 1], vel[i, 2] = -frequency*y[i, 2], frequency*y[i, 1]
        a2 = (np.array(groups)[:, -1:]/100)**2
        ec, pc, e0, p0, work = self.energy(y, vel)
        on = coupling[:, 0]*work
        table = {}
        self.audit(ec-np.array(training)[:, 4:].sum(axis=1), pc)
        for j in [1, 2, 4]:
            self.advance(y, vel, coupling, self.rate//(1 if j == 4 else 2))
            final, transfer, e1, p1, work = self.energy(y, vel)
            off = -coupling[:, 0]*work
            self.audit(final+e1-ec-e0-on-off, p1-p0)
            u = y[:, 0]**2
            diff = y[:, 1]**2+y[:, 2]**2-a2
            kick = np.linalg.norm(diff, axis=1)/np.sqrt(self.period)
            quarter = self.period//4
            direct = u[:, 3*quarter]-u[:, quarter]
            plus = np.concatenate([u[:, quarter:], u[:, :quarter]], axis=1)
            minus = np.concatenate([u[:, -quarter:], u[:, :-quarter]], axis=1)
            score = 2*np.sum((plus-minus)*y[:, 0]*vel[:, 0], axis=1)/self.period
            for i, group in enumerate(groups):
                if group[0] and j == 2:
                    continue
                values = [direct[i], score[i], *training[i], e0[i], on[i], off[i],
                          e1[i], final[i], kick[i], transfer[i]]
                table[group+(j,)] = np.array(values)
        if details:
            print("FD cells, rate, energy and momentum errors", self.period,
                  self.rate, self.worst, flush=True)
        assert max(self.worst) < 1e-7
        return table


def outcome(value, bit):
    if abs(value) <= 1e-9:
        return 0
    return 1 if bit*value > 0 else -1


def verify(details):
    tests, controls = labels()
    data = read("tests.csv")
    extra = read("controls.csv")
    assert list(data) == tests and list(extra) == controls
    data.update(extra)
    coarse = Replay(72, 128).replay(tests, controls, details)
    fine = Replay(108, 256).replay(tests, controls, details)
    changes = []
    for keys in (tests, controls):
        refinement = np.max([abs(fine[k]-coarse[k]) for k in keys], axis=0)
        cross = np.max([abs(fine[k]-data[k]) for k in keys], axis=0)
        if details:
            print(len(keys), "refinement", refinement, "cross", cross)
        assert max(refinement.max(), cross.max()) < 1e-7
        assert max(refinement[1], cross[1]) < 1e-9
        for k in keys:
            for col in (0, 1):
                bit = k[3]
                if outcome(fine[k][col], bit) != outcome(data[k][col], bit):
                    changes.append((k, col, fine[k][col], data[k][col]))
    if details:
        for mode in range(6):
            for flag in ([True, False] if mode == 0 else [True]):
                keys = [k for k in data if k[0] == mode and (k[1] == k[2]) == flag]
                print("Mode", mode, "match", flag,
                      [Counter(outcome(fine[k][i], k[3]) for k in keys) for i in (0, 1)])
        short = [k for k in tests if k[5] <= 2 and k[7] == 1]
        for col in (0, 1):
            gaps = [fine[k][col]*k[1]*k[2]*k[3] for k in short if col or not k[4]]
            print("Short", col, "count", len(gaps), "minimum", min(gaps),
                  "correct", sum(x > 1e-9 for x in gaps))
    assert not changes, changes[:5]
    print("623 verified 1008 fresh trials and 160 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
