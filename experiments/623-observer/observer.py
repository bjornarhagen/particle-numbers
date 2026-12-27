"""Training through a fixed reference and a fresh unknown carrier."""

import csv
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
K = np.pi/3
LABELS = "mode r theta s phase delay4 amp100 time2".split()
FIELDS = ("D M train0 on1 off1 train1 stored reset probe0 on2 off2 probe1 "
          "observer kick transfer").split()


def cases():
    for mode in range(6):
        signs = (-1, 1)
        for r, theta, bit in product(signs, repeat=3):
            if mode and theta != r:
                continue
            if mode:
                choices = ((0, 1), (2, 4), (25,))
            else:
                choices = ((0, 1, 3), (1, 2, 4, 6, 8, 12, 16), (18, 25))
            for phase, delay, amp in product(*choices):
                yield mode, r, theta, bit, phase, delay, amp


class Grid:
    def __init__(self, cells, rate):
        self.cells, self.rate = cells, rate
        self.x = np.arange(cells)*6/cells
        self.wave = 2j*np.pi*np.fft.fftfreq(cells, d=6/cells)
        self.laplace = self.wave**2
        self.errors = np.zeros(2)

    def monitor(self, de, dp):
        self.errors = np.maximum(self.errors, [np.max(abs(de)), np.max(abs(dp))])

    def force(self, y, g):
        lap = np.fft.ifft(self.laplace*np.fft.fft(y))
        c, v = y[:, 0].real, y[:, 1]
        u, i = c*c, abs(v)**2
        lap[:, 0] = lap[:, 0].real+c*(1-u-2*g*i)
        lap[:, 1] += v*(1-16*i-2*g*u)
        return lap

    def advance(self, y, p, g, steps):
        dt = 1/self.rate
        for _ in range(steps):
            midpoint = y+(.5*dt)*p
            k1 = self.force(y, g)
            k2 = self.force(midpoint, g)
            k3 = self.force(midpoint+(.25*dt*dt)*k1, g)
            k4 = self.force(y+dt*p+(.5*dt*dt)*k2, g)
            y = y+dt*p+(dt*dt/6)*(k1+k2+k3)
            p = p+(dt/6)*(k1+2*k2+2*k3+k4)
        return y, p

    def accounts(self, y, p, g):
        c, v = y[:, 0].real, y[:, 1]
        w, q = p[:, 0].real, p[:, 1]
        gradient = np.fft.ifft(self.wave*np.fft.fft(y))
        cx, vx = gradient[:, 0].real, gradient[:, 1]
        ec = (.5*(w*w+cx*cx)+.25*(1-c*c)**2).mean(axis=1)
        ev = (.5*(abs(q)**2+abs(vx)**2)+4*(abs(v)**2-1/16)**2).mean(axis=1)
        interaction = (g*c*c*abs(v)**2).mean(axis=1)
        pc = -(w*cx).mean(axis=1)
        pv = -(q.conj()*vx).real.mean(axis=1)
        return ec, ev, interaction, pc, pv

    def train(self, groups):
        # One prepared state per training setting, shared across the fresh probes.
        mode, r, phase = np.array(groups).T[:, :, None]
        reference = np.where(mode == 3, 0., .5)*np.exp(
            1j*((mode != 4)*2*K*self.x+phase*np.pi/3))
        v = .25*(np.exp(1j*r*K*self.x)+reference)
        y = np.stack((np.ones_like(v), v), axis=1)
        p = np.zeros_like(y)
        g = (mode != 1).astype(float)
        _, initial, on, _, _ = self.accounts(y, p, g)
        y, p = self.advance(y, p, g, self.rate//8)
        start, end, interaction, pc, pv = self.accounts(y, p, g)
        self.monitor(start+end+interaction-initial-on, pc+pv)
        # The source is now discarded. Zero placeholders always have zero force.
        y[:, 1], p[:, 1] = 0., 0.
        archive = {}
        for j in range(1, 17):
            y, p = self.advance(y, p, 0., self.rate//4)
            stored, _, _, momentum, _ = self.accounts(y, p, 0.)
            self.monitor(stored-start, momentum-pc)
            if j not in (1, 2, 4, 6, 8, 12, 16):
                continue
            for i, (m, direction, a) in enumerate(groups):
                values = (initial[i], on[i], -interaction[i], end[i], stored[i],
                          -stored[i] if m == 2 else 0.)
                c, w = y[i, 0].copy(), p[i, 0].copy()
                if m == 2:
                    c.fill(1.)
                    w.fill(0.)
                archive[m, direction, a, j] = c, w, values
        return archive

    def run(self):
        keys = list(cases())
        trained = self.train(sorted({(i[0], i[1], i[4]) for i in keys}))
        inputs = [trained[m, r, ph, d] for m, r, _, _, ph, d, _ in keys]
        c, w, start = map(np.array, zip(*inputs, strict=True))
        mode, _, theta, bit, _, _, a100 = np.array(keys).T[:, :, None]
        amplitude = a100/100
        v = amplitude*np.exp(1j*(theta*K*self.x+np.pi/7))
        q = 1j*bit*np.sqrt(1+K*K+16*amplitude**2)*v
        g = (mode != 5).astype(float)
        y, p = np.stack((c, v), 1), np.stack((w, q), 1)
        ec, initial, on, pc0, pv0 = self.accounts(y, p, g)
        self.monitor(ec-start[:, 4]-start[:, 5], pc0)
        data = {}
        offset = self.cells//4
        for half in range(1, 5):
            y, p = self.advance(y, p, g, self.rate//2)
            ec1, ev1, interaction, pc1, pv1 = self.accounts(y, p, g)
            self.monitor(ec1+ev1+interaction-ec-initial-on, pc1+pv1-pc0-pv0)
            if half == 3:
                continue
            c1 = y[:, 0].real
            u, ut = c1**2, 2*p[:, 0].real*c1
            direct = u[:, offset]-u[:, -offset]
            contrast = np.roll(u, -offset, axis=1)-np.roll(u, offset, axis=1)
            mean = (ut*contrast).mean(axis=1)
            kick = np.mean((abs(y[:, 1])**2-amplitude**2)**2, axis=1)**.5
            result = np.column_stack((direct, mean, start, initial, on, -interaction,
                                      ev1, ec1, kick, pc1))
            for i, key in enumerate(keys):
                if not key[0] or half != 2:
                    data[key+(half,)] = result[i]
        print("Fourier", self.cells, self.rate, "energy, momentum errors", self.errors,
              flush=True)
        assert max(self.errors) < 1e-7
        return data


def decisions(row):
    return tuple(int(np.sign(x)) if abs(x) > 1e-9 else 0 for x in row[:2])


def save(name, keys, low, high):
    errors = np.array([abs(low[key]-high[key]) for key in keys])
    assert np.max(errors) < 1e-7 and np.max(errors[:, 1]) < 1e-9
    print(name, len(keys), "refinement", errors.max(axis=0))
    changes = rounding = 0
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(LABELS+FIELDS)
        for key in keys:
            row = high[key]
            scaled = np.rint(row*1e12).astype(np.int64)
            changes += decisions(row) != decisions(low[key])
            rounding += decisions(row) != decisions(scaled/1e12)
            out.writerow((*key, *scaled))
    print("Coarse, rounding changes", changes, rounding)


if __name__ == "__main__":
    low = Grid(64, 128).run()
    high = Grid(128, 256).run()
    main = sorted(k for k in high if k[0] == 0)
    extra = sorted(k for k in high if k[0])
    assert len(main) == 1008 and len(extra) == 160
    save("tests.csv", main, low, high)
    save("controls.csv", extra, low, high)
