"""Centered space differences, RK4, and a separate perturbation experiment."""

import argparse
import csv
from math import factorial, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OBS = np.arange(-48., 48., .125)
TIMES = (10, 18, 20)
L, R = OBS <= -2, OBS >= 2


def shape(z):
    f = np.zeros_like(z)
    df = np.zeros_like(z)
    mask = np.abs(z) < 8
    y = z[mask]*np.pi/16
    f[mask] = np.cos(y)**16
    df[mask] = -np.pi*np.tan(y)*f[mask]
    return f, df


def incident(x, mode, scale):
    z = x+9
    wave, slope = shape(z)
    y = np.zeros((2, len(x)), complex)
    p = np.zeros_like(y)
    if mode == 1:
        y[0] = 1+.15*np.cos(2*z)*wave
        p[0] = .15*sqrt(6)*(np.sin(2*z)*wave-np.cos(2*z)*slope/3)
    else:
        # Signed phase, or zero displacement in the blank trial.
        sign = {0: 1, 2: -1, 3: 0}[mode]
        angle = sign*.7*wave
        y[0] = np.cos(angle)+1j*np.sin(angle)
        p[0] = -sign*.7j*slope*y[0]
    w = x-9
    env, diff = shape(w)
    carrier = scale*(np.cos(2*w)-1j*np.sin(2*w))
    y[1] = env*carrier
    p[1] = (2*diff*carrier-5j*y[1])/sqrt(5)
    return y, p


def size2(y):
    return y.real*y.real+y.imag*y.imag


class Difference:
    def __init__(self, cells, rate):
        self.cells = cells
        self.sample = cells//8
        self.rate = rate
        self.x = np.arange(-48*cells, 48*cells)/cells
        self.edge = np.abs(self.x) >= 40
        self.data = {}
        self.drift = self.boundary = self.phase = self.symmetry = 0.
        # Twelfth-order central difference coefficients.
        self.weights = [2*(-1)**(i+1)*cells**2*factorial(6)**2 /
                        (i*i*factorial(6-i)*factorial(6+i)) for i in range(1, 7)]

    def laplace(self, y):
        ext = np.concatenate((y[:, -6:], y, y[:, :6]), axis=1)
        center = 2*y
        lap = np.zeros_like(y)
        n = y.shape[1]
        for i, w in enumerate(self.weights, 1):
            lap += w*(ext[:, 6-i:n+6-i]+ext[:, 6+i:n+6+i]-center)
        return lap

    def field(self, y, g):
        a = self.laplace(y)
        h = 1-size2(y[0])
        v = size2(y[1])
        a[0] += y[0]*(h-g*v)
        a[1] += y[1]*(g*h-1-16*v)
        return a

    def energy(self, y, p, g):
        z = y.copy()
        z[0] -= 1
        gradient = -np.sum((z.conjugate()*self.laplace(z)).real)
        v = size2(y[1])
        r = size2(y[0])-1
        potential = r*r/4+v/2+4*v*v+g*r*v/2
        return ((gradient+np.sum(size2(p)))/2+np.sum(potential))/self.cells

    def run(self, y, p, g, duration):
        dt = 1/self.rate
        a, b, c = dt/2, dt**2/4, dt**2/6
        for _ in range(duration*self.rate):
            p1 = self.field(y, g)
            half = y+a*p
            p2 = self.field(half, g)
            p3 = self.field(half+b*p1, g)
            y += dt*p
            p4 = self.field(y+2*b*p2, g)
            y += c*(p1+p2+p3)
            p += (dt/6)*(p1+2*p2+2*p3+p4)

    def solve(self, mode, denominator, g, stop):
        y, p = incident(self.x, mode, 1/denominator if denominator else 0.)
        goal = self.energy(y, p, g)
        t0 = 0
        active = g
        for t in (10, 16, 18, 20):
            self.run(y, p, active, t-t0)
            t0 = t
            if t == stop:
                goal += g*np.sum((1-size2(y[0]))*size2(y[1]))/(2*self.cells)
                active = 0
            if goal:
                self.drift = max(self.drift, abs(self.energy(y, p, active)/goal-1))
            edge = y[:, self.edge].copy()
            edge[0] -= 1
            self.boundary = max(self.boundary, np.max(np.abs(edge)),
                                np.max(np.abs(p[:, self.edge])))
            if mode == 0 and denominator == 0:
                f, df = shape(self.x+9-t)
                expected = np.exp(.7j*f)
                self.phase = max(self.phase, np.max(np.abs(y[0]-expected)),
                                 np.max(np.abs(p[0]+.7j*df*expected)))
            self.data[mode, denominator, g, stop, t] = np.array(
                [*y[:, ::self.sample], *p[:, ::self.sample]])

    def fields(self, mode, den, g, stop, t):
        if (mode, den, g, stop, t) not in self.data:
            self.solve(mode, den, g, stop)
        return self.data[mode, den, g, stop, t]

    def measure(self, mode, g, stop, den, t):
        actual = self.fields(mode if mode != 2 else 0, den, g, stop, t)
        u, v = actual[:2]
        blank, base = self.fields(3, den, g, stop, t)[:2]
        ref = self.fields(1 if mode == 1 else 0, 0, 2, 0, t)[0]-1
        if mode == 2:
            conjugate = self.fields(2, den, g, stop, t)
            self.symmetry = max(self.symmetry, np.max(np.abs(actual[::2].conj()-conjugate[::2])),
                                np.max(np.abs(actual[1::2]-conjugate[1::2])))
            base = conjugate[1]
        a = u-blank
        one = size2(a)
        two = size2(v)
        m = sqrt(.125*sum(size2(v[L]-base[L])))
        h = sqrt(.125*sum(size2(a[R]-ref[R])))
        if not g:
            assert max(m, h) < 1e-9
        overlap = 8*sum(one*two)/(sum(one)*sum(two))
        force = (0 if stop else g)*sqrt(sum((size2(u)-1)**2*two)/sum(two))
        return np.array([m, m*den**(1 if mode == 1 else 3), h*den**2, sum(one[R])/sum(one),
                         sum(two[L])/sum(two), overlap, force])

    def source(self, y, phase):
        # V, A_phase, A_empty and the difference of the cubic coefficients.
        v, a, b, w = y
        radial = (phase.conjugate()*a).real
        amp = size2(v)
        z = self.laplace(y)
        z[0] -= v
        z[1] -= 2*(radial+amp)*phase
        z[2] -= 2*(b.real+amp)
        z[3] -= w+4*(radial-b.real)*v
        return z

    def perturbation(self):
        # The leading probe is the same for both launches. Its cubic
        # self-force therefore cancels in the difference equation.
        y = np.zeros((4, len(self.x)), complex)
        p = np.zeros_like(y)
        y[0], p[0] = (z[1] for z in incident(self.x, 3, 1))
        dt = 1/self.rate
        errors = []
        phase = np.exp(.7j*shape(self.x+9)[0])
        for i in range(1, 20*self.rate+1):
            mid = np.exp(.7j*shape(self.x+9-(i-.5)*dt)[0])
            end = np.exp(.7j*shape(self.x+9-i*dt)[0])
            a = self.source(y, phase)
            b = self.source(y+dt*p/2, mid)
            c = self.source(y+dt*p/2+dt*dt*a/4, mid)
            d = self.source(y+dt*p+dt*dt*b/2, end)
            y += dt*p+dt*dt*(a+b+c)/6
            p += dt*(a+2*b+2*c+d)/6
            phase = end
            if i in (18*self.rate, 20*self.rate):
                t = i//self.rate
                signal = self.fields(0, 64, 2, 0, t)[1]
                reference = self.fields(3, 64, 2, 0, t)[1]
                expected = y[3, ::self.sample][L]
                measured = (signal-reference)[L]*64**3
                errors.append(sqrt(sum(size2(measured-expected))/sum(size2(expected))))
        return errors


def keys():
    main = [(k, 2, 0, n, t) for k in (0, 1) for n in (16, 32, 64) for t in TIMES]
    tests = [(2, 2, 0, 16, t) for t in TIMES]
    tests.extend((k, 0, 0, 16, t) for k in (0, 1) for t in TIMES)
    tests.extend((k, 2, 16, n, t) for k in (0, 1) for n in (16, 64) for t in (18, 20))
    return main, tests


def reproduce(cells, rate, detail):
    method = Difference(cells, rate)
    data = {k: method.measure(*k) for section in keys() for k in section}
    profiles = method.perturbation()
    if detail:
        print("cells/unit", cells, "steps/unit", rate, "energy", method.drift,
              "edge", method.boundary, "travel", method.phase,
              "conjugacy", method.symmetry, "cubic errors", profiles, flush=True)
    assert method.drift < 1e-5 and method.boundary < 1e-7
    assert method.phase < 1e-6 and method.symmetry < 1e-9
    return data, profiles


def predict(data, errors):
    fail = []
    for k in (0, 1):
        for t in (18, 20):
            for n in (16, 32, 64):
                v = data[k, 2, 0, n, t]
                if v[3] <= .75 or v[4] <= .9 or 10*v[5] >= data[k, 2, 0, n, 10][5]:
                    fail.append(("localization", k, n, t))
                if v[0] <= 1e-9 or v[2] <= n*n*1e-8:
                    fail.append(("signal", k, n, t))
                if n != 32 and data[k, 2, 16, n, t][0] <= v[0]/2:
                    fail.append(("switch", k, n, t))
            a, b = data[k, 2, 0, 32, t], data[k, 2, 0, 64, t]
            if not (abs(a[0]/b[0]-(2 if k else 8)) < (.2 if k else 1)
                    and abs(4*a[2]/b[2]-4) < .5):
                fail.append(("power", k, t))
    if max(errors) >= .15:
        fail.append(("coefficient", errors))
    return fail


def verify(details):
    low, _ = reproduce(16, 128, details)
    high, profiles = reproduce(24, 256, details)
    factors = np.array([10**11]+[10**7]*6)
    floor = np.array([1e-10]+[1e-7]*6)
    refinement, between = 0., 0.
    for name, cases in zip(("tests.csv", "controls.csv"), keys()):
        with (HERE/name).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == "kind g stop den t record scaled push right left overlap force".split()
            rows = [tuple(map(int, r)) for r in reader]
        assert len(rows) == len(cases)
        for row, key in zip(rows, cases):
            assert len(row) == 12 and row[:5] == key
            tol = floor+.005*np.abs(high[key])
            a = np.max(np.abs(high[key]-low[key])/tol)
            b = np.max(np.abs(row[5:]/factors-high[key])/(tol+.5/factors))
            assert max(a, b) <= 1, (key, a, b, high[key], low[key], row[5:])
            refinement, between = max(refinement, a), max(between, b)
    if details:
        print("refinement / tolerance", refinement, "cross-check / tolerance", between)
    print("551 verified 18 main and 17 control rows, misses", predict(high, profiles))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
