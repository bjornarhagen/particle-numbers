"""Centered differences, symmetric divided variables, and raw physical fields."""

import argparse
import csv
from math import factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CLOCK = (32, 64, 96, 120, 127, 128, 129, 136, 192)


def bump(x):
    theta, slope = np.zeros_like(x), np.zeros_like(x)
    mask = abs(x) < .5
    denom = .25-x[mask]**2
    theta[mask] = np.exp(4-1/denom)/2
    slope[mask] = -2*x[mask]*theta[mask]/denom**2
    return theta, slope


class Difference:
    def __init__(self, cells):
        self.rate = 4*cells
        self.center = 8*cells
        self.x = np.arange(-8*cells, 8*cells)/cells
        self.weights = [2*(-1)**(i+1)*cells**2*factorial(6)**2 /
                        (i*i*factorial(6-i)*factorial(6+i)) for i in range(1, 7)]
        self.early = self.raw_gap = 0.

    def laplacian(self, y):
        n = len(self.x)
        z = np.concatenate((y[:, -6:], y, y[:, :6]), axis=1)
        result = np.zeros_like(y)
        twice = 2*y
        for j, w in enumerate(self.weights, 1):
            result += w*(z[:, 6+j:n+6+j]+z[:, 6-j:n+6-j]-twice)
        return result

    def physical(self, t, y):
        c, u, v = y
        mass = u*u+v*v
        field = self.laplacian(y)
        field[0] += self.q*(1-c*c-2*mass)*c
        field[1:] += self.q*(1-2*c*c-16*mass)*y[1:]
        return field

    def terms(self, t, y):
        # H± = H ± r² q T, W± = B ± r D.
        b, d = y[:3], y[3:6]
        x = self.x if y.ndim == 2 else np.array([0.])
        left = bump(-x-t-1)[0]
        right = bump(x-t-1)[0]
        wave = np.array([np.cos(right)+np.cos(left)-1, np.sin(right), np.sin(left)])/4
        if y.ndim == 1:
            wave = wave[:, 0]
        r = self.r
        v = wave+r*b
        even = 2*np.sum(wave*b, axis=0)+r*np.sum(b*b+r*r*d*d, axis=0)
        even += 2*r*r*(b[1]*d[2]+b[2]*d[1])
        odd = 2*np.sum(v*d, axis=0)+2*(b[1]*b[2]+r*r*d[1]*d[2])
        return v, even, odd

    def divided(self, t, y):
        r, q = self.r, self.q
        h, z = y[6:]
        v, i, j = self.terms(t, y)
        squared = h*h+(r*r*q*z)**2
        mean_force = 2*squared+16*q*i
        odd_force = 4*r*q*h*z+16*q*j
        mean_c = 7*q/8-r*(squared+2*q*i)
        odd_c = -2*(r*h*z+j)
        field = self.laplacian(y)
        field[:3] -= mean_force*v+r**3*odd_force*y[3:6]
        field[3:6] -= r*mean_force*y[3:6]+odd_force*v
        field[6] += mean_c*h+(r*r*q)**2*odd_c*z
        field[7] += mean_c*z+odd_c*h
        return field

    def advance(self, field, y, p):
        dt = 1/self.rate
        for tick in range(1, 3*self.rate+1):
            t = (tick-1)*dt
            a = field(t, y)
            u = p+dt*a/2
            b = field(t+dt/2, y+dt*p/2)
            v = p+dt*b/2
            c = field(t+dt/2, y+dt*u/2)
            w = p+dt*c
            d = field(t+dt, y+dt*v)
            y += dt*(p+2*u+2*v+w)/6
            p += dt*(a+2*b+2*c+d)/6
            if tick % (self.rate//64) == 0:
                yield tick//(self.rate//64), y[:, self.center].copy()

    def raw(self, rho):
        right, dr = bump(self.x-1)
        left, dl = bump(-self.x-1)
        angle, speed = right+rho*left, -dr-rho*dl
        y = np.array([np.ones_like(angle), np.cos(angle)/4, np.sin(angle)/4])
        p = np.array([np.zeros_like(angle), -y[2]*speed, y[1]*speed])
        return {t: (v[0]**2, v[1]**2+v[2]**2)
                for t, v in self.advance(self.physical, y, p) if t in CLOCK}

    def trial(self):
        y = np.zeros((8, len(self.x)))
        y[6] = 1
        for t, v in self.advance(self.divided, y, np.zeros_like(y)):
            if t > 32 and t not in CLOCK:
                continue
            _, _, j = self.terms(t/64, v)
            h, z = v[6:]
            k = -4*h*z
            if t <= 32:
                self.early = max(self.early, abs(2*j), abs(k))
            if t in CLOCK:
                yield t, (2*j, k), ((h+self.r**2*self.q*z)**2, (h-self.r**2*self.q*z)**2)

    def simulate(self, details):
        tests, controls = {}, {}
        for den in (1, 8):
            self.q = 1/(den*den)
            plus, minus = self.raw(1), self.raw(-1)
            for code in (0, 1, 2, 4, 8, 16):
                self.r = (code/(16*den))**2
                readings = {}
                for tick, (j, k), pair in self.trial():
                    tests[den, code, tick] = j, k
                    readings[tick] = pair
                    if code == 16:
                        a, b = plus[tick], minus[tick]
                        self.raw_gap = max(self.raw_gap, abs(a[0]-pair[0]), abs(b[0]-pair[1]),
                                           abs(a[1]-b[1]-j*self.q**2))
            calibration = readings[128]
            direction = np.sign(calibration[0]-calibration[1])
            threshold = sum(calibration)/2
            for t, (x, y) in readings.items():
                controls[den, t] = x, y, (x-threshold)*direction, (threshold-y)*direction
            if details:
                print(self.rate, den, "direct physical gap", self.raw_gap, "early", self.early,
                      "ε=1", tests[den, 16, 128], flush=True)
        z = (np.arange(8192)+.5)/8192
        b = np.mean((1.5-z)**2*np.sin(bump(z-.5)[0]))**2/4096
        if details:
            print("B", b, "multiples", [tests[8, c, 128][1]/b for c in (0, 1, 2, 4, 8, 16)])
        assert len(tests) == 108 and len(controls) == 18 and self.early < 1e-7
        return tests, controls


def compare(name, labels, width, first, second, details):
    change = cross = (0.,)
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == labels.split()
        for key, row in zip(sorted(second), reader, strict=True):
            assert tuple(map(int, row[:width])) == key
            for j, (a, b, raw) in enumerate(zip(first[key], second[key], row[width:], strict=True)):
                tol = 1e-9 if width == 2 else 1e-5*max(1e-4, abs(b))
                change = max(change, (abs(a-b)/tol, key, j, a, b))
                cross = max(cross, (abs(int(raw)/1e14-b)/tol, key, j, b, int(raw)/1e14))
    if details:
        print(name, "tolerance ratios refinement", change, "cross", cross)
    assert max(change[0], cross[0]) < 1


def verify(details):
    low, high = Difference(64), Difference(128)
    a, b = low.simulate(details)
    c, d = high.simulate(details)
    assert high.raw_gap < 1e-9
    compare("tests.csv", "den code t64 J K", 3, a, c, details)
    compare("controls.csv", "den t64 plus minus marginPlus marginMinus", 2, b, d, details)
    print("601 verified 108 normalized comparisons and 18 blank receiver pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
