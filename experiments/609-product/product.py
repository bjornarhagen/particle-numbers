"""Quadratic velocity at the common return, subtracting no measured baseline."""

import csv
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TAU = 2*pi
PERIODS = (1, 2, 4, 8, 16, 32)


class Return:
    def __init__(self, a4, s, t, alpha8, beta8):
        self.a = a4/10000
        self.s, self.t = s, t
        self.alpha, self.beta = alpha8/8, beta8/8
        self.k = -.5+self.alpha*self.a
        self.mean = (s+t)/3
        self.rest = (s-self.mean, t-self.mean, -self.mean)
        self.w = sqrt(2*(1-2*self.k))
        self.v = sqrt(2*(1+self.k))
        self.duration = TAU+self.beta*self.a
        self.initial = self.energy((s, t, 0.), (0., 0., 0.))
        self.drift = 0.

    def energy(self, z, speed):
        normalized = tuple((2+self.a*x)*x for x in z)
        potential = (1+self.k)*sum(y*y for y in normalized)-self.k*sum(normalized)**2
        return .25*potential+.5*sum(v*v for v in speed)

    def rhs(self, u, state):
        # x/a = z = L + a W, L is the exact linear solution.
        # W'' = -2GW - G(z²) - 2z Gz - a z G(z²).
        a, k = self.a, self.k
        common, transverse = self.mean*cos(self.w*u), cos(self.v*u)
        x, y, z, p, q, r = state
        i = common+transverse*self.rest[0]+a*x
        j = common+transverse*self.rest[1]+a*y
        l = common+transverse*self.rest[2]+a*z
        hx = i*i-k*(j*j+l*l)
        hy = j*j-k*(l*l+i*i)
        hz = l*l-k*(i*i+j*j)
        ax = -2*(x-k*(y+z))-hx-2*i*(i-k*(j+l))-a*i*hx
        ay = -2*(y-k*(z+x))-hy-2*j*(j-k*(l+i))-a*j*hy
        az = -2*(z-k*(x+y))-hz-2*l*(l-k*(i+j))-a*l*hz
        return p, q, r, ax, ay, az

    def step(self, time, y, h):
        a = self.rhs(time, y)
        b = self.rhs(time+h/2, [x+h*g/2 for x, g in zip(y, a)])
        c = self.rhs(time+h/2, [x+h*g/2 for x, g in zip(y, b)])
        d = self.rhs(time+h, [x+h*g for x, g in zip(y, c)])
        return [x+h*(f+2*g+2*j+k)/6 for x, f, g, j, k in zip(y, a, b, c, d)]

    def physical(self, time, y, exact=False):
        c, d, p, q = 1., 1., 0., 0.
        if not exact:
            c, d = cos(self.w*time), cos(self.v*time)
            p, q = -self.w*sin(self.w*time), -self.v*sin(self.v*time)
        z = [self.mean*c+v*d+self.a*x for x, v in zip(y[:3], self.rest)]
        rate = [self.mean*p+v*q+self.a*x for x, v in zip(y[3:], self.rest)]
        self.drift = max(self.drift, abs(self.energy(z, rate)/self.initial-1))
        return z[-1], rate[-1]/self.a, self.mean*(p-q)/self.a

    def solve(self, turns, rate):
        h = self.duration/rate
        y = [0.]*6
        for i in range(1, max(turns)*rate+1):
            y = self.step((i-1)*h, y, h)
            if i % (rate//8):
                continue
            exact = i % rate == 0 and self.alpha == self.beta == 0
            x, velocity, linear = self.physical(i*h, y, exact)
            if i % rate == 0 and i//rate in turns:
                m = i//rate
                predicted = m*(pi*self.s*self.t+(self.s+self.t)*(TAU*self.alpha-self.beta))
                read = -2*(1+self.a*x)*velocity
                margin = -self.s*self.t*read
                yield m, (x, velocity, linear, predicted, read, margin,
                          int(margin > 0), int(margin > 1))


def sweep(rate):
    tests, controls, drift = {}, {}, 0.
    for a, s, t in product((1, 10, 100, 400, 1000), (-1, 1), (-1, 1)):
        model = Return(a, s, t, 0, 0)
        for m, values in model.solve(PERIODS, rate):
            tests[a, s, t, m] = values
        drift = max(drift, model.drift)
        if a not in (1, 100):
            continue
        controls[a, s, t, 0, 0] = tests[a, s, t, 1]
        axes = [(x, 0) for x in (-4, -2, -1, 1, 2, 4)]
        axes += [(0, x) for x in (-16, -8, -1, 1, 8, 16)]
        for i, j in axes:
            model = Return(a, s, t, i, j)
            controls[a, s, t, i, j] = dict(model.solve((1,), rate))[1]
            drift = max(drift, model.drift)
    print("rate", rate, "max relative energy drift", drift, flush=True)
    assert drift < 1e-6 and len(tests) == 120 and len(controls) == 104
    return tests, controls


def write(name, header, low, high):
    worst = max((abs(x-y)/max(1., abs(y)), key, j, x, y)
                for key in high for j, (x, y) in enumerate(zip(low[key], high[key])))
    print(name, "refinement", worst, "smallest absolute margin",
          min((abs(row[5]), key) for key, row in high.items()), flush=True)
    assert worst[0] < 1e-6
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow((header+" X velocity linear predicted read margin hit safe").split())
        for key in sorted(high):
            row = high[key]
            out.writerow((*key, *(round(y*1e9) for y in row[:6]), *row[6:]))


if __name__ == "__main__":
    low, high = sweep(1024), sweep(2048)
    for rows in high:
        for a in sorted(set(key[0] for key in rows)):
            group = [row for key, row in rows.items() if key[0] == a]
            error = max(abs(r[1]-r[3]) for r in group)
            print(a, len(group), "hit", sum(r[6] for r in group),
                  "safe", sum(r[7] for r in group), "max prediction error", error)
    write("tests.csv", "a4 s t m", low[0], high[0])
    write("controls.csv", "a4 s t alpha8 beta8", low[1], high[1])
