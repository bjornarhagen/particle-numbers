"""Single remote leaf reading after a half-turn of all normal modes."""

import csv
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODES = {13: (7, 17), 37: (23, 47)}


def coefficient(m):
    # Return exact R = A + e B/sqrt(3) for matching inputs,
    # and R = C for opposite inputs. All three numbers are rational.
    p, q = MODES[m]
    assert p*p+q*q == 2*m*m and p % 2 == q % 2 == m % 2 == 1
    c = 1-F(p*p, m*m)

    def j(n, u, v):
        return F(m*m, 2)*(F(1, n*n-(u-v)**2)+F(1, n*n-(u+v)**2))

    a = (4*(j(m, q, m)+j(m, p, m))-2*j(m, m, m))/3
    a += 4*c*(j(m, q, m)-j(m, p, m))/9
    b = F(0)
    opposite = 2*j(m, m, m)
    for n, orientation in ((q, 1), (p, -1)):
        uu = j(n, q, q)+j(n, p, p)+2*j(n, p, q)
        hh = j(n, q, q)+j(n, p, p)-2*j(n, p, q)
        uh = j(n, q, q)-j(n, p, p)
        mass = uu+2*j(n, m, m)
        mean = -mass/3-2*c*uh/9, -c*hh/3
        central = -c*mass/9, -hh-2*c*uh/3
        a += (mean[0]+orientation*central[0])/2
        b += (mean[1]+orientation*central[1])/2
        opposite -= (1+orientation*c/3)*j(n, m, m)
    assert opposite == -16*c*c/(3*(1-c*c)*(9-c*c))
    return a, b, opposite


class Relay:
    def __init__(self, m, a6, e, s, t, alpha64=0, beta2=0):
        self.m, self.e, self.s, self.t = m, e, s, t
        self.a = a6/1e6
        self.alpha, self.beta = alpha64/64, beta2/2
        self.c = 1-(MODES[m][0]/m)**2
        self.k0 = -e*self.c/sqrt(3)
        self.k = self.k0+self.alpha*sqrt(self.a)
        self.fast = sqrt(2*(1-e*sqrt(3)*self.k))
        self.slow = sqrt(2*(1+e*sqrt(3)*self.k))
        self.dark = sqrt(2)
        self.T = m*pi/sqrt(2)
        self.offset = self.beta*self.a**.25
        self.x = 2*s/(1+sqrt(1+2*self.a*s))
        self.y = 2*t/(1+sqrt(1+2*self.a*t))
        self.mean = (self.x+self.y)/3
        self.drift = 0.
        u, v, w = coefficient(m)
        self.limit = float(u)+e*float(v)/sqrt(3) if s == t else float(w)

    def project(self, f, g, d):
        leaf = self.mean*((f+g)*.5-d)
        center = self.e*sqrt(3)*self.mean*(f-g)*.5
        return leaf+self.x*d, leaf+self.y*d, leaf, center

    def position(self, time):
        return self.project(cos(self.fast*time), cos(self.slow*time), cos(self.dark*time))

    def derivative(self, l, state):
        # x/a=L+aW for the exact linear launch. Evolve W.
        x, y, z, b, u, v, w, d = state
        a, k = self.a, self.k
        r, s, t, h = l[0]+a*x, l[1]+a*y, l[2]+a*z, l[3]+a*b
        z1 = -2*(x-k*b)-(1+a*r)*(r*r-k*h*h)-2*r*(r-k*h)
        z2 = -2*(y-k*b)-(1+a*s)*(s*s-k*h*h)-2*s*(s-k*h)
        z3 = -2*(z-k*b)-(1+a*t)*(t*t-k*h*h)-2*t*(t-k*h)
        z4 = (-2*(b-k*(x+y+z))-(1+a*h)*(h*h-k*(r*r+s*s+t*t))
              -2*h*(h-k*(r+s+t)))
        return u, v, w, d, z1, z2, z3, z4

    def energy(self, state, l, tau):
        rate = self.project(-self.fast*sin(self.fast*tau), -self.slow*sin(self.slow*tau),
                            -self.dark*sin(self.dark*tau))
        x = [u+self.a*v for u, v in zip(l, state)]
        v = [u+self.a*w for u, w in zip(rate, state[4:])]
        p, q, r, z = [(2+self.a*u)*u for u in x]
        total = .5*sum(u*u for u in v)+.25*(p*p+q*q+r*r+z*z-2*self.k*z*(p+q+r))
        self.drift = max(self.drift, abs(total/2-1))

    def solve(self, periods, rate):
        state = [0.]*8
        start = 0.
        l = self.position(0.)
        self.energy(state, l, 0.)
        for n in range(1, periods+1):
            end = n*self.T+self.offset
            steps = int(rate*(end-start))+1
            dt = (end-start)/steps
            for i in range(1, steps+1):
                now = start+dt*i
                mid = self.position(now-dt/2)
                a = self.derivative(l, state)
                b = self.derivative(mid, [x+dt*p/2 for x, p in zip(state, a)])
                c = self.derivative(mid, [x+dt*p/2 for x, p in zip(state, b)])
                l = self.position(now)
                d = self.derivative(l, [x+dt*p for x, p in zip(state, c)])
                state = [x+dt*(p+2*q+2*r+s)/6 for x, p, q, r, s in zip(state, a, b, c, d)]
                if not (i % (rate//8)) or i == steps:
                    self.energy(state, l, now)
            start = end
            linear = l[2]/self.a if self.alpha or self.beta else 0.
            output = linear+state[2]
            shift = self.T**2*self.alpha**2/(4*(1-self.c**2))-self.k0**2*self.beta**4/6
            predicted = self.limit*(n % 2)+(self.s+self.t)*shift
            reading = output*(2+self.a**2*output)
            margin = self.s*self.t*reading
            hit = int(margin > 0) if abs(margin) > 1e-7 else -1
            yield output, linear, predicted, reading, margin, hit, int(margin > .25)


def simulate(rate):
    cases, controls = {}, {}
    drift = 0.
    axes = [(u, 0) for u in (-4, -2, -1, 1, 2, 4)]
    axes += [(0, u) for u in (-6, -4, -2, -1, 1, 2, 4, 6)]
    for m, a6 in product(MODES, (1, 100, 10000, 50000)):
        for e, s, t in product((-1, 1), repeat=3):
            model = Relay(m, a6, e, s, t)
            for n, row in enumerate(model.solve(3, rate), 1):
                cases[m, a6, e, s, t, n] = row
            drift = max(drift, model.drift)
            if m == 13 and a6 in (1, 10000) and e == 1:
                for i, j in axes:
                    model = Relay(m, a6, e, s, t, i, j)
                    controls[a6, s, t, i, j] = next(model.solve(1, rate))
                    drift = max(drift, model.drift)
        print("rate triple a6 drift", rate, m, a6, drift, flush=True)
    assert drift < 1e-6 and len(cases) == 192 and len(controls) == 112
    return cases, controls


def write(name, head, first, second):
    worst = max((abs(u-v)/max(1., abs(v)), key, j, u, v) for key in second
                for j, (u, v) in enumerate(zip(first[key], second[key])))
    guard = min((abs(abs(row[4])-1e-7), key) for key, row in second.items())
    print(name, "refinement", worst, "closest to guard", guard, flush=True)
    assert worst[0] < 1e-6
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow((head+" position linear predicted read margin hit safe").split())
        for key, row in sorted(second.items()):
            out.writerow((*key, *(round(u*1e9) for u in row[:5]), *row[5:]))


if __name__ == "__main__":
    for m in MODES:
        a, b, c = coefficient(m)
        print("m", m, "exact A B C", a, b, c, "values",
              float(a)+float(b)/sqrt(3), float(a)-float(b)/sqrt(3), float(c), flush=True)
    low, high = simulate(160), simulate(320)
    for m, e, n in product(MODES, (-1, 1), (1, 2, 3)):
        rows = [r for key, r in high[0].items() if (key[0], key[2], key[-1]) == (m, e, n)]
        print("m e n", m, e, n, "counts - 0 +",
              [sum(row[5] == h for row in rows) for h in (-1, 0, 1)])
    for a in (1, 10000):
        rows = [row for key, row in high[1].items() if key[0] == a]
        print("stress", a, "hits safe", sum(r[5] == 1 for r in rows), sum(r[6] for r in rows))
    write("tests.csv", "m a6 e s t n", low[0], high[0])
    write("controls.csv", "a6 s t alpha64 beta2", low[1], high[1])
