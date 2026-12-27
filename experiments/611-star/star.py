"""Equal-energy star launches. RK4 on the nonlinear correction."""

import csv
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OMEGA = 2/sqrt(5)
T = pi*sqrt(5)
AXES = tuple((i, 0) for i in (-4, -2, -1, 1, 2, 4))
AXES += tuple((0, i) for i in (-32, -16, -8, 8, 16, 32))


class Star:
    def __init__(self, a5, e, s, t, alpha16=0, beta16=0):
        a = self.a = a5/1e5
        self.e, self.s, self.t = e, s, t
        self.alpha, self.beta = alpha16/16, beta16/16
        self.k0 = -3*e/(5*sqrt(2))
        self.k = self.k0+self.alpha*a
        self.fast = sqrt(2*(1-e*self.k*sqrt(2)))
        self.slow = sqrt(2*(1+e*self.k*sqrt(2)))
        self.dark = sqrt(2)
        u, v = [2*q/(1+sqrt(1+2*a*q)) for q in (s, t)]
        self.mid = (u+v)/4
        self.diff = (u-v)/2
        self.drift = 0.

    def modes(self, f, l, d):
        avg, split = self.mid*(f+l), self.diff*d
        return avg+split, avg-split, self.e*sqrt(2)*self.mid*(f-l)

    def position(self, tau):
        return self.modes(cos(self.fast*tau), cos(self.slow*tau), cos(self.dark*tau))

    def movement(self, tau):
        return self.modes(-self.fast*sin(self.fast*tau), -self.slow*sin(self.slow*tau),
                          -self.dark*sin(self.dark*tau))

    def force(self, base, state):
        # x/a = L+aW. W starts at rest with zero displacement.
        p, q, r, pd, qd, rd = state
        a, k = self.a, self.k
        x, y, z = base[0]+a*p, base[1]+a*q, base[2]+a*r
        hx = x*x-k*z*z
        hy = y*y-k*z*z
        hz = z*z-k*(x*x+y*y)
        ax = -2*(p-k*r)-hx*(1+a*x)-2*x*(x-k*z)
        ay = -2*(q-k*r)-hy*(1+a*y)-2*y*(y-k*z)
        az = -2*(r-k*(p+q))-hz*(1+a*z)-2*z*(z-k*(x+y))
        return pd, qd, rd, ax, ay, az

    def inspect(self, state, launch, tau):
        a = self.a
        linear = self.movement(tau)
        x = [l+a*c for l, c in zip(launch, state[:3])]
        v = [l+a*c for l, c in zip(linear, state[3:])]
        u, w, z = [(2+a*r)*r for r in x]
        energy = sum(p*p for p in v)/2+(u*u+w*w+z*z-2*self.k*(u+w)*z)/4
        self.drift = max(self.drift, abs(energy/2-1))
        return x[2], v[2]/a, linear[2]/a

    def solve(self, periods, rate):
        state = [0.]*6
        assert self.inspect(state, self.position(0.), 0.) == (0., 0., 0.)
        tau, base = 0., self.position(0.)
        for m in range(1, periods+1):
            # Same absolute time error on every requested return.
            end = m*T+self.beta*self.a
            dt = (end-tau)/rate
            for i in range(1, rate+1):
                now = tau+i*dt
                mid = self.position(now-dt/2)
                a = self.force(base, state)
                b = self.force(mid, [z+dt*u/2 for z, u in zip(state, a)])
                c = self.force(mid, [z+dt*u/2 for z, u in zip(state, b)])
                base = self.position(now)
                d = self.force(base, [z+dt*u for z, u in zip(state, c)])
                state = [z+(dt/6)*(p+2*q+2*r+s) for z, p, q, r, s in zip(state, a, b, c, d)]
                if not (i % (rate//8)):
                    position, velocity, linear = self.inspect(state, base, now)
            tau = end
            if self.alpha == self.beta == 0:
                linear = 0.
                velocity = state[5]
                position = self.a*state[2]
            if self.s == self.t:
                leading = 3*pi*m/(10*OMEGA)*(1+self.e/sqrt(2))
            else:
                leading = -5*self.e*sin(2*pi*m*sqrt(10))/12
            leading += (self.s+self.t)*(m*T*self.alpha+2*self.k0*self.beta)
            reading = -2*(1+self.a*position)*velocity
            margin = -self.s*self.t*reading
            yield (position, velocity, linear, leading, reading, margin,
                   int(margin > 0), int(margin > .125))


def run(rate):
    cases, shifts = {}, {}
    drift = 0.
    for a5, e, s, t in product((1, 10, 100, 1000, 5000, 10000), (-1, 1), (-1, 1), (-1, 1)):
        model = Star(a5, e, s, t)
        for m, row in enumerate(model.solve(8, rate), 1):
            cases[a5, e, s, t, m] = row
        drift = max(drift, model.drift)
        if e == 1 and a5 in (1, 1000):
            for i, j in AXES:
                model = Star(a5, e, s, t, i, j)
                for m, row in enumerate(model.solve(2, rate), 1):
                    shifts[a5, s, t, m, i, j] = row
                drift = max(drift, model.drift)
    print("rate", rate, "worst drift", drift, flush=True)
    assert len(cases) == 384 and len(shifts) == 192 and drift < 1e-6
    return cases, shifts


def write(name, fields, low, high):
    diff = max((abs(x-y)/max(1., abs(y)), key, j, x, y)
               for key in high for j, (x, y) in enumerate(zip(low[key], high[key])))
    print(name, "refine", diff, "closest to threshold",
          min((abs(row[5]-v), key, v) for key, row in high.items() for v in (0., .125)))
    assert diff[0] < 1e-6
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow((fields+" position velocity linear predicted read margin hit safe").split())
        for key, row in sorted(high.items()):
            out.writerow((*key, *(round(u*1e9) for u in row[:6]), *row[6:]))


def report(cases, shifts):
    for a5, e in sorted({k[:2] for k in cases}):
        worst = [min(row[5] for key, row in cases.items()
                     if key[:2] == (a5, e) and key[-1] == m) for m in range(1, 9)]
        print("a5 e margins", a5, e, worst, flush=True)
    for a5, m in product((1, 1000), (1, 2)):
        data = [row for key, row in shifts.items() if key[0] == a5 and key[3] == m]
        print("stress", a5, m, "hit", sum(r[6] for r in data),
              "safe", sum(r[7] for r in data), "error", max(abs(r[1]-r[3]) for r in data))


if __name__ == "__main__":
    first, second = run(1024), run(2048)
    report(*second)
    write("tests.csv", "a5 e s t m", first[0], second[0])
    write("controls.csv", "a5 s t m alpha16 beta16", first[1], second[1])
