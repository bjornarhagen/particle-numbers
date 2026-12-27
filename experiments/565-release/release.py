"""Test memory and reversal on a moving detector. Fourier evolution."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source551.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"551-packets"/"packets.py"
SPEC = spec_from_file_location("source551", SOURCE)
wave = module_from_spec(SPEC)
SPEC.loader.exec_module(wave)
SIGNS = (-1, 1)
BASE = (28, -4, 65, 72)
LEFT = wave.SAMPLE <= -2


def norm(y):
    return np.sqrt(np.sum(np.abs(y)**2)/8)


def read(data, i=0):
    z = abs(data[1])**2
    mid = 317+i
    value = z[mid]
    assert value > 0
    curvature = (2*value-z[mid-4]-z[mid+4])/value
    slope = (z[mid-1]-z[mid+1])/value
    return value, curvature, slope


class Release(wave.Simulation):
    def __init__(self, level):
        super().__init__(level)
        self.frames = {}
        self.errors = {}
        self.controls = {}
        assert np.array_equal(self.x[::level], wave.SAMPLE)

    def launch(self, tag):
        n, a, amp, ref, s, r = tag
        f, df = wave.bump(self.x+9-a/8)
        h, dh = wave.bump(self.x-9)
        y = wave.launch(self.x, -1, n)
        y[0] = np.exp(.01j*(s*amp*f+r*ref*h))
        y[2] = .01j*(-s*amp*df+r*ref*dh)*y[0]
        return y

    def advance(self, y, g, ticks):
        # Ticks of 1/8. An integral number of Fourier steps on each grid.
        count = ticks*(self.rate//8)
        if count == 0:
            return
        wave.kick(y, self.a/2, g)
        for step in range(count):
            if step:
                wave.kick(y, self.a, g)
            wave.drift(y, self.long)
            wave.kick(y, (self.a+self.b)/2, g)
            wave.drift(y, self.reverse)
            wave.kick(y, (self.a+self.b)/2, g)
            wave.drift(y, self.long)
        wave.kick(y, self.a/2, g)

    def work(self, y):
        jump = 96/self.size*np.sum((1-abs(y[0])**2)*abs(y[1])**2)
        assert abs(self.energy(y, 0)-self.energy(y, 2)-jump) < 1e-12
        return jump

    def sample(self, y, g, total, n):
        self.balance = max(self.balance, abs(self.energy(y, g)/total-1))
        far = y[:, abs(self.x) >= 40]
        far[0] -= 1
        self.edge = max(self.edge, np.max(abs(far)))
        out = y[:, ::self.stride].copy()
        out[1::2] *= n
        return out

    def sweep(self, r):
        key = BASE+(1, r)
        y = self.launch(key)
        start = self.energy(y, 2)
        self.evolve(y, 2, 12)
        for q in range(48, 81):
            if q > 48:
                self.advance(y, 2, 2)
            self.sample(y, 2, start, key[0])
            z = y.copy()
            expected = start+self.work(y)
            self.advance(z, 0, (80-q)*2)
            final = self.sample(z, 0, expected, key[0])
            self.controls[(1, *key, q, 0, 0)] = read(final)
            if q in (64, 80):
                other = self.frames[key, 0 if q == 64 else 2, 20]
                assert norm(final-other) < 1e-7

    def trial(self, key):
        n = key[0]
        state = self.launch(key)
        start = self.energy(state, 2)
        origin = self.sample(state, 2, start, n)
        self.evolve(state, 2, 16)
        release = self.sample(state, 2, start, n)
        target = release.copy()
        target[2:] *= -1
        origin[2:] *= -1
        for g in (0, 2):
            current = state.copy()
            goal = start if g else start+self.work(state)
            self.frames[key, g, 16] = release
            self.evolve(current, g, 2)
            self.frames[key, g, 18] = self.sample(current, g, goal, n)
            if g == 0:
                self.advance(current, 0, 15)
                around = current.copy()
                for j in (-1, 0, 1):
                    if j > -1:
                        self.advance(around, 0, 1)
                    frame = self.sample(around, 0, goal, n)
                    if j == 0:
                        current = around.copy()
                    for i in (-1, 0, 1):
                        self.controls[(0, *key, 64, j, i)] = read(frame, i)
            else:
                self.evolve(current, g, 2)
            self.frames[key, g, 20] = self.sample(current, g, goal, n)
            # Change the sign of the detector velocity, then try holding it.
            errors = []
            for factor in (-1, 1):
                copy = current.copy()
                copy[3] *= factor
                self.evolve(copy, g, 4)
                back = self.sample(copy, g, goal, n)
                errors.append(norm((back-target)[1::2]))
            self.errors[key, g] = errors
            if g:
                current[2:] *= -1
                self.evolve(current, g, 4)
                back = self.sample(current, g, goal, n)
                self.evolve(current, g, 16)
                initial = self.sample(current, g, goal, n)
                self.errors[key, "all"] = [norm(back-target), norm(initial-origin)]

    def normalized(self, key, g):
        profile = abs(self.frames[key, g, 20][1, LEFT])**2
        return profile/norm(profile)

    def collect(self):
        keys = [(n, a, *pair, s, r) for n, a, pair, s, r in
                product((28, 56), (-4, 4), ((65, 72), (72, 65)), SIGNS, SIGNS)]
        for k in keys:
            self.trial(k)
        for r in SIGNS:
            self.sweep(r)
        tests = {}
        for g in (0, 2):
            d = self.normalized(BASE+(1, 1), g)-self.normalized(BASE+(1, -1), g)
            d /= norm(d)
            for key in keys:
                full, left = [], []
                for t in (16, 18, 20):
                    y = self.frames[key, g, t]
                    other = self.frames[(*key[:-1], -key[-1]), g, t]
                    full.append(norm((y-other)[1::2]))
                    left.append(norm(abs(y[1, LEFT])**2-abs(other[1, LEFT])**2))
                    mirror = self.frames[(*key[:4], -key[4], -key[5]), g, t].copy()
                    mirror[::2] = mirror[::2].conj()
                    self.sign = max(self.sign, np.max(abs(y-mirror)))
                score = np.dot(self.normalized(key, g), d)/8
                tests[(*key, g)] = (*full, *left, *read(y)[1:], score,
                                    *self.errors[key, g], *self.errors[key, "all"])
        print("grid", self.size, "drift", self.balance, "edge", self.edge,
              "sign", self.sign, flush=True)
        assert self.balance < 1e-5 and self.edge < 1e-7 and self.sign < 1e-8
        assert len(tests) == 64 and len(self.controls) == 354
        return tests, self.controls


def report(tests, controls):
    for g in (0, 2):
        group = [(k[4]*k[5], v, k[:4] != BASE) for k, v in tests.items() if k[6] == g]
        print("g", g, "minimum distances", [min(v[i] for p, v, held in group)
                                           for i in range(6)])
        print("correct curve, slope, projection held",
              sum(p == (1 if v[6] <= .067 else -1) for p, v, held in group),
              sum(p == (1 if v[7] <= .065 else -1) for p, v, held in group),
              sum(p == (1 if v[8] >= 0 else -1) for p, v, held in group if held))
        print("lowest signed held projection", min(p*v[8] for p, v, held in group if held))
        print("error ranges", [(min(v[i] for p, v, h in group), max(v[i] for p, v, h in group))
                               for i in range(9, 13)])
    print("all offsets slope correct",
          sum(k[5]*k[6] == (1 if v[2] <= .065 else -1)
              for k, v in controls.items() if not k[0]))
    for q in range(48, 81):
        print("switch", q, "difference",
              controls[(1, *BASE, 1, 1, q, 0, 0)][0]-controls[(1, *BASE, 1, -1, q, 0, 0)][0])


def decisions(row):
    if len(row) == 3:
        return row[1] <= .067, row[2] <= .065
    return (row[6] <= .067, row[7] <= .065, row[8] >= 0,
            *(x > .001 for x in row[:6]), row[9] < 1e-5, row[9] > .001,
            row[10] > .001, row[11] < 1e-5, row[12] < 1e-5)


def save(name, labels, data):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(labels.split())
        for k, v in sorted(data.items()):
            out.writerow((*k, *(round(1e7*item) for item in v)))
    print(name, len(data))


if __name__ == "__main__":
    low = Release(1).collect()
    high = Release(2).collect()
    for coarse, fine in zip(low, high):
        change = max(abs(a-b) for k in fine for a, b in zip(coarse[k], fine[k]))
        print("refinement", change)
        assert change < 1e-5
        assert all(decisions(fine[k]) == decisions(coarse[k]) for k in fine)
    report(*high)
    save("tests.csv", "den a signal reference sigma rho g d16 d18 d20 j16 j18 j20 "
         "curve slope projection detector forward both launch", high[0])
    save("controls.csv", "mode den a signal reference sigma rho q j i center curve slope", high[1])
