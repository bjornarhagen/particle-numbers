"""Three real waves. Test a causal return by changing the middle mask."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source587.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"587-cascade"/"cascade.py"
SPEC = spec_from_file_location("source587", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
wave = base.wave
EARLY, GATE, LATE = slice(225), slice(225, 352), slice(352, None)


def launches():
    for amp in (-12, -6, 0, 6, 12):
        for m in (-1, 0, 1):
            yield 0, amp, m
    for mode in (1, 2):
        for m in (0, 1):
            yield mode, 12, m
    yield 3, 12, 0


class Echo(base.Chain):
    def __init__(self, factor):
        super().__init__(factor)
        self.reader = int(np.argmin(abs(self.x+32)))
        self.edge_mask = abs(self.x) >= 86
        self.k = 2*np.pi*np.fft.rfftfreq(self.size, self.dx)
        self.long = wave.wave_step(self.k, self.a)
        self.reverse = wave.wave_step(self.k, self.b)

    def prepare(self, key):
        mode, amp, m = key
        self.scale = amp/100 if amp else 1.
        self.background = float(amp != 0)
        masks, slopes = [], []
        for x, sign in zip((0, 16, 32), (mode in (0, 2), m, mode in (0, 1))):
            f, df = wave.bump(2*(self.x+x))
            masks.append(.75*sign*f)
            slopes.append(1.5*sign*df)
        self.masks = np.array(masks)
        self.derivatives = np.array(slopes)
        assert np.max(np.count_nonzero(self.masks, axis=0)) <= 1
        y = np.zeros((6, self.size))
        y[:3] = self.background
        f, df = wave.bump(2*self.x)
        y[0] += self.scale*f*np.cos(2*self.x)
        y[3] = self.scale*(4*df*np.cos(2*self.x)/np.sqrt(6)-np.sqrt(6)*f*np.sin(2*self.x))
        return y

    def force(self, y, dt):
        a, b, c = 1-y[:3]**2 if self.background else -2*y[:3]
        g, h, r = self.masks
        local = np.array([a-g*b-r*c, b-g*a-h*c, c-h*b-r*a])
        if self.background:
            local *= y[:3]
        y[3:] += dt*local

    def advance(self, y):
        self.force(y, self.a/2)
        for tick in range(self.rate//16):
            if tick:
                self.force(y, self.a)
            for j, (co, si, vel) in enumerate((self.long, self.reverse, self.long)):
                if j:
                    self.force(y, (self.a+self.b)/2)
                hat = np.fft.rfft(y)
                wave, speed = hat[:3], hat[3:]
                rotated = np.empty_like(hat)
                rotated[:3] = co*wave+si*speed
                rotated[3:] = vel*wave+co*speed
                y[:] = np.fft.irfft(rotated)
        self.force(y, self.a/2)

    def trial(self, key):
        y = self.prepare(key)
        rates, readings = [], []
        drift = residual = 0.
        for half in range(1281):
            if half:
                self.advance(y)
            a, b, c = 1-y[:3]**2 if self.background else -2*y[:3]
            links = .5*np.array([a*b, b*c, c*a])
            rates.append(self.dx*np.sum(self.derivatives*links))
            if half % 2:
                continue
            tick = half//2
            value = (y[0, self.reader]-self.background)/self.scale
            readings.append(value)
            if not tick % 8 or 224 <= tick <= 352:
                self.frames[key+(tick,)] = value, y[3, self.reader]/self.scale
            if tick % 8:
                continue
            slope = np.fft.irfft(1j*self.k*np.fft.rfft(y[:3]))
            free = .5*np.sum(slope*slope+y[3:]**2)+.25*np.sum(a*a+b*b+c*c)
            energy = self.dx*(free-np.sum(self.masks*links))
            momentum = -self.dx*np.sum(slope*y[3:])
            if tick == 0:
                total, initial = energy, momentum
            drift = max(drift, abs(energy/total-1))
            self.planned = max(self.planned, abs(momentum-initial-base.integral(rates[::2])))
            residual = max(residual, abs(momentum-initial-base.integral(rates)/2))
            far = y[:, self.edge_mask]
            far[:3] -= self.background
            self.edge = max(self.edge, np.max(abs(far)))
        self.controls[key] = np.array(readings), drift, residual

    def collect(self):
        self.planned = 0.
        for key in launches():
            self.trial(key)
        self.delta = {}
        stats = {}
        for key, (record, drift, residual) in self.controls.items():
            mode, amp, m = key
            difference = record-self.controls[mode, amp, 0][0]
            self.delta[key] = difference
            peak = GATE.start+int(np.argmax(abs(difference[GATE]))) if m else 0
            maxima = [np.max(abs(difference[part])) for part in (EARLY, GATE, LATE)]
            stats[key] = (*maxima, peak, difference[peak], drift, residual)
        error = np.max([v[5:] for v in stats.values()], axis=0)
        print(self.size, "energy and momentum", error, "edge", self.edge,
              "original impulse error at 1/8", self.planned, flush=True)
        assert self.edge < 1e-7 and max(error) < 1e-5
        assert len(stats) == 20 and len(self.frames) == 3860
        return self.frames, stats

    def report(self):
        direct = self.controls[1, 12, 0][0]-self.controls[3, 12, 0][0]
        print("local return", np.max(abs(direct[GATE])))
        odd = self.delta[0, 0, 1]+self.delta[0, 0, -1]
        print("linear sum, gate and late", np.max(abs(odd[GATE])), np.max(abs(odd[LATE])))
        for m in (1, -1):
            for amp in (12, 6):
                slope = .5*(self.delta[0, amp, m]+self.delta[0, -amp, m])
                print("middle", m, "amp", amp, "central error",
                      np.max(abs(slope[GATE]-self.delta[0, 0, m][GATE])))


def save(name, labels, rows, exact=()):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("mode amp m "+labels).split())
        for key, values in sorted(rows.items()):
            writer.writerow((*key, *(v if j in exact else round(1e10*v)
                                     for j, v in enumerate(values))))
    print(name, len(rows))


if __name__ == "__main__":
    solver = Echo(2)
    low, high = Echo(1).collect(), solver.collect()
    for j, (a, b) in enumerate(zip(low, high)):
        change = max((abs(x-y)/max(1., abs(y)), k, i) for k in b
                     for i, (x, y) in enumerate(zip(a[k], b[k], strict=True))
                     if not (j == 1 and i == 3 and b[k][1] <= 1e-6))
        print("refinement", change)
        assert change[0] < 1e-5
    solver.report()
    save("tests.csv", "t8 Z velocity", high[0])
    save("controls.csv", "before first later time8 peak energy impulse", high[1], (3,))
