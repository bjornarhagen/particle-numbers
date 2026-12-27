"""Counterpropagating twists, exact divided differences and Fourier RK4."""

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
READ = (32, 64, 96, 120, 127, 128, 129, 136, 192)
CODES = (0, 1, 2, 4, 8, 16)


def theta(z):
    a = np.zeros_like(z)
    good = (z > 0) & (z < 1)
    y = z[good]
    a[good] = .5*np.exp(4-1/(y*(1-y)))
    return a


def wave(x, t):
    right = theta(x-t-.5)
    left = theta(-x-t-.5)
    return .25*np.array([np.cos(right+left), np.sin(right), np.sin(left)])


def gaps(y, background, r, q):
    # First launch is rho=-1. W is its three-component carrier
    # residual. D=(Wplus-W)/r and T=(Hplus-H)/(r²q), H=C/epsilon.
    h, t = y[:2]
    w, d = y[2:5], y[5:]
    extra = w+r*d
    hp = h+r*r*q*t
    j = np.sum((2*background+r*(extra+w))*d, axis=0)
    j += 2*(extra[1]*extra[2]+w[1]*w[2])
    return j, -(hp+h)*t, hp


class Spectrum:
    def __init__(self, cells):
        self.rate = cells*4
        self.mid = 8*cells
        self.x = np.arange(-self.mid, self.mid)/cells
        self.laplace = -(2*np.pi*np.fft.rfftfreq(len(self.x), 1/cells))**2
        self.early = 0.

    def field(self, y, background):
        q, r = self.q, self.r
        result = np.fft.irfft(self.laplace*np.fft.rfft(y))
        h, t = y[:2]
        w, d = y[2:5], y[5:]
        j, _, hp = gaps(y, background, r, q)
        remainder = 2*np.sum(background*w, axis=0)+r*(w[0]**2+(w[1]-w[2])**2)
        force = 2*h*h+16*q*remainder
        v = background+r*w
        potential = .875*q-r*(h*h+2*q*remainder)
        result[0] += potential*h
        result[1] += potential*t-(r*(hp+h)*t+2*j)*hp
        result[2:5] -= force*v
        result[5:] -= r*force*d+(2*r*q*(hp+h)*t+16*q*j)*(v+r*r*d)
        return result

    def trial(self, den, code):
        self.q = den**-2
        self.r = self.q*(code/16)**2
        y = np.zeros((8, len(self.x)))
        p = np.zeros_like(y)
        y[0] = 1
        dt = 1/self.rate
        initial = wave(self.x, 0)
        rows = {}
        for i in range(1, 3*self.rate+1):
            middle = wave(self.x, (i-.5)*dt)
            final = wave(self.x, i*dt)
            a = self.field(y, initial)
            b = self.field(y+.5*dt*p, middle)
            c = self.field(y+.5*dt*p+.25*dt**2*a, middle)
            d = self.field(y+dt*p+.5*dt**2*b, final)
            y += dt*p+(dt**2/6)*(a+b+c)
            p += dt/6*(a+2*b+2*c+d)
            initial = final
            if i % (self.rate//64) == 0:
                tick = i//(self.rate//64)
                value = y[:, self.mid]
                j, k, hp = gaps(value, final[:, self.mid], self.r, self.q)
                if tick <= 32:
                    self.early = max(self.early, abs(j), abs(k))
                if tick in READ:
                    rows[tick] = (j, k, hp**2, value[0]**2)
        return rows

    def collect(self):
        tests, controls = {}, {}
        for den in (1, 8):
            for code in CODES:
                rows = self.trial(den, code)
                for tick, row in rows.items():
                    tests[den, code, tick] = row[:2]
            a, b = rows[128][2:]
            threshold = (a+b)/2
            direction = 1 if a >= b else -1
            for tick, (_, _, plus, minus) in rows.items():
                controls[den, tick] = (plus, minus, direction*(plus-threshold),
                                       direction*(threshold-minus))
        print("rate", self.rate, "early", self.early, flush=True)
        assert self.early < 1e-7 and len(tests) == 108 and len(controls) == 18
        return tests, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        for key, values in sorted(rows.items()):
            out.writerow((*key, *(round(v*1e14) for v in values)))
    print(name, len(rows))


def report(tests, controls):
    z = np.arange(4096)/4096
    bound = np.mean((1.5-z)**2*np.sin(theta(z)))**2/4096
    print("B", bound, "K/B", [tests[8, c, 128][1]/bound for c in CODES])
    for den in (1, 8):
        a, b, c = [np.array(tests[den, code, 128]) for code in (0, 1, 2)]
        print("den", den, "limits", a, "ratios", abs((c-a)/(b-a)))
        for radius in (0, 1, 8):
            signed = [controls[den, t][2:] for t in (128-radius, 128, 128+radius)]
            print("timing", radius, "min margins", np.min(signed, axis=0))
        print("nonpositive after arrival", [(key, v) for key, v in tests.items()
                                            if key[0] == den and key[2] > 32 and min(v) <= 0])


if __name__ == "__main__":
    low, high = Spectrum(64).collect(), Spectrum(128).collect()
    for i, (a, b) in enumerate(zip(low, high)):
        worst = max((abs(x-y)/(max(1e-4, abs(y))*1e-5 if i == 0 else 1e-9), k, j, x, y)
                    for k in b for j, (x, y) in enumerate(zip(a[k], b[k])))
        print("refinement/tolerance", worst)
        assert worst[0] < 1
    report(*high)
    save("tests.csv", "den code t64 J K", high[0])
    save("controls.csv", "den t64 plus minus marginPlus marginMinus", high[1])
