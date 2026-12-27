"""Static separated interactions on a periodic line. Three live wave fields."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source565.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"565-release"/"release.py"
SPEC = spec_from_file_location("source565", SOURCE)
old = module_from_spec(SPEC)
SPEC.loader.exec_module(old)
wave = old.wave
OBS = np.arange(-512, 512)/8
GAP = (OBS > -14) & (OBS < -8)
SOURCE_ZONE = abs(OBS) <= 8
Y = abs(OBS+22) <= 8
MID = int(np.argmin(abs(OBS+22)))
TIMES = (15, 20, 23, 26, 30, 33, 36)
BASE = (0, 28, -4, 65, 72)
HEADER = "mode den a signal reference sigma rho"


def norm(x):
    return np.sqrt(np.sum(abs(x)**2)/8)


def integrate(data, step, blank):
    power = np.sum(data[::step]**2, axis=0)
    power -= (data[0]**2+data[-1]**2)/2
    power *= step/64
    total = np.sum(power)
    if blank:
        assert total < 1e-12
        return total, 0.
    left = np.sum(power[OBS[Y] < -22])+.5*power[64]
    return total, left/total


class Corridor(old.Release):
    def __init__(self, factor):
        super().__init__(factor)
        self.size = 1024*factor
        self.x = np.arange(-self.size//2, self.size//2)*128/self.size
        self.k = 2*np.pi*np.fft.fftfreq(self.size, 128/self.size)
        self.long = wave.wave_step(self.k, self.a)
        self.reverse = wave.wave_step(self.k, self.b)
        self.edge_mask = abs(self.x) >= 56
        self.blocked = 0.
        assert np.array_equal(self.x[::factor], OBS)

    def prepare(self, key):
        mode, n, *params = key
        u, v, p, q = self.launch((n, *params))
        self.g = 2*wave.bump(self.x)[0]*(mode != 1)
        self.h = 2*wave.bump(self.x+22)[0]*(mode != 2)
        assert not np.any(self.g*self.h)
        if mode == 3:
            v[:] = q[:] = 0
        return np.array([u, v, np.ones_like(u), p, q, np.zeros_like(u)])

    def force(self, y, step):
        u, v, c, p, q, w = y
        a, b, d = 1-abs(u)**2, abs(v)**2, 1-abs(c)**2
        p += step*(a-self.g*b)*u
        q += step*(self.g*a+self.h*d-1-16*b)*v
        w += step*(d-self.h*b)*c

    def advance(self, y):
        # Fourth-order split integration over 1/8, no changes at sample times.
        self.force(y, self.a/2)
        for tick in range(self.rate//8):
            if tick:
                self.force(y, self.a)
            for index, (co, si, vel) in enumerate((self.long, self.reverse, self.long)):
                if index:
                    self.force(y, (self.a+self.b)/2)
                freq = np.fft.fft(y)
                update = np.empty_like(freq)
                update[:3] = co*freq[:3]+si*freq[3:]
                update[3:] = vel*freq[:3]+co*freq[3:]
                y[:] = np.fft.ifft(update)
        self.force(y, self.a/2)

    def energy(self, y):
        a, b, c = 1-abs(y[0])**2, abs(y[1])**2, 1-abs(y[2])**2
        potential = ((a-self.g*b)**2+(c-self.h*b)**2+
                     (16-self.g**2-self.h**2)*b*b)/4+b/2
        gradient = np.fft.ifft(1j*self.k*np.fft.fft(y[:3]))
        return (np.sum(potential)+np.sum(abs(gradient)**2+abs(y[3:])**2)/2)*128/self.size

    def trial(self, key):
        y = self.prepare(key)
        n = key[1]
        initial = self.energy(y)
        images = []
        early = center = 0.
        for j in range(289):
            if j:
                self.advance(y)
            image = n**2*(1-abs(y[2, ::self.stride])**2)
            images.append(image[Y])
            if j <= 120:
                early = max(early, np.max(abs(image)))
            if j <= 184:
                center = max(center, abs(image[MID]))
            if j % 8 == 0:
                self.balance = max(self.balance, abs(self.energy(y)/initial-1))
                far = y[:, self.edge_mask]
                far[[0, 2]] -= 1
                self.edge = max(self.edge, np.max(abs(far)))
                if j//8 in TIMES:
                    state = y[:, ::self.stride].copy()
                    state[[1, 4]] *= n
                    self.frames[key+(j//8,)] = (state, image, self.h[::self.stride])
        data = np.array(images)
        total, fraction = integrate(data, 2, key[0] >= 2)
        finer = integrate(data, 1, key[0] >= 2)[1]
        if key[0] >= 2:
            self.blocked = max(self.blocked, np.max(abs(data)))
        self.controls[key] = (total, fraction, finer, early, center)

    def collect(self):
        signs = (-1, 1)
        for n, a, amp, s, r in product((28, 56), (-4, 4), (65, 72), signs, signs):
            self.trial((0, n, a, amp, 137-amp, s, r))
        for mode, s, r in product((1, 2, 3), signs, signs):
            self.trial((mode, *BASE[1:], s, r))
        tests, summary = {}, {}
        for key, (state, image, mask) in self.frames.items():
            s, r, t = key[-3:]
            mirror = self.frames[key[:5]+(-s, -r, t)][0].copy()
            mirror[[0, 3]] = mirror[[0, 3]].conj()
            self.sign = max(self.sign, np.max(abs(state-mirror)))
            opposite, other, _ = self.frames[key[:6]+(-r, t)]
            gap = norm(state[1, GAP]-opposite[1, GAP])
            change = norm(image[Y]-other[Y])
            if key[0]:
                self.blocked = max(self.blocked, change)
            tests[key] = (gap, norm(state[1, SOURCE_ZONE]), norm(state[1, Y]),
                          image[MID], change, norm(mask[Y]*abs(state[1, Y])**2))
        plus, minus = [self.controls[BASE+(1, r)][1] for r in (1, -1)]
        for key, (total, frac, finer, early, center) in self.controls.items():
            answer = 1 if abs(frac-plus) <= abs(frac-minus) else -1
            summary[key] = (total, frac, finer, answer if not key[0] else 0, early, center)
        print("grid", self.size, "energy", self.balance, "edge", self.edge,
              "sign", self.sign, "leak", self.blocked, flush=True)
        assert self.balance < 1e-5 and max(self.edge, self.sign, self.blocked) < 1e-7
        assert len(tests) == 308 and len(summary) == 44
        return tests, summary


def report(tests, summary):
    held = [(k, v) for k, v in summary.items() if not k[0] and k[:5] != BASE]
    print("calibration", [summary[BASE+(1, r)][1] for r in (1, -1)],
          "correct", sum(v[3] == k[5]*k[6] for k, v in held), "of", len(held))
    print("early", max(v[4] for v in summary.values()), max(v[5] for v in summary.values()),
          "quadrature", max(abs(v[1]-v[2]) for v in summary.values()))
    for t in TIMES:
        rows = [v for k, v in tests.items() if not k[0] and k[-1] == t]
        print(t, "min", np.min(rows, axis=0), "max", np.max(rows, axis=0))


def save(name, labels, data):
    with (ROOT/name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(HEADER.split()+labels.split())
        for key, values in sorted(data.items()):
            table.writerow((*key, *(v if len(key) == 7 and i == 3 else round(v*1e8)
                                     for i, v in enumerate(values))))
    print(name, len(data))


if __name__ == "__main__":
    low = Corridor(1).collect()
    high = Corridor(2).collect()
    for coarse, fine in zip(low, high):
        error = max(abs(a-b)/max(1, abs(b)) for k in fine
                    for a, b in zip(coarse[k], fine[k]))
        print("refinement", error)
        assert error < 1e-5
    report(*high)
    save("tests.csv", "t gap source receiver center distance drive", high[0])
    save("controls.csv", "total R finer answer early early_center", high[1])
