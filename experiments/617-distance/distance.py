"""Arbitrarily long input paths by an exact endpoint spectral measure."""

import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, lcm, pi, prod, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
getcontext().prec = 86
TWO = D(2).sqrt()
OUTER = ((1, 7), (6, 37), (228, 1405), (1, 6), (37, 228), (1405, 8658))


def real(q):
    return D(q.numerator)/q.denominator


def odd(a, b):
    return (F(b*b-2*a*b-a*a, b*b+a*a), F(b*b+2*a*b-a*a, b*b+a*a))


def nodes(d, case):
    pairs = [odd(*OUTER[case])]
    for j in range(2, (d+1)//2+1):
        pairs.append(odd(1, 18+2*j))
    return pairs


class Path:
    def __init__(self, d, pairs):
        self.d = d
        self.f = [f for pair in pairs for f in pair]
        if d % 2 == 0:
            self.f.append(F(1))
        assert len(self.f) == d+1 and all(t.numerator % 2 == t.denominator % 2 == 1
                                         for t in self.f)
        self.clock = lcm(*(x.denominator for x in self.f))
        self.nodes = t = [1-x*x for x in self.f]
        assert t[0] == max(t) and sorted(t) == sorted(-v for v in t)
        w = [F(99, 200)]*2+[F(1, 100*(d-1))]*(d-1)
        self.weights = list(map(real, w))
        # Values of monic orthogonal polynomials on the exact nodes.
        p = [F(1)]*(d+1)
        last = [F(0)]*(d+1)
        norms = []
        self.q = []
        for i in range(d+1):
            h = sum(v*x*x for v, x in zip(w, p))
            root = real(h).sqrt()
            self.q.append([real(x)/root for x in p])
            coeff = h/norms[-1] if i else 0
            norms.append(h)
            last, p = p, [z*x-coeff*y for z, x, y in zip(t, p, last)]
        assert not any(p)
        self.squares = [x/y for x, y in zip(norms[1:], norms)]
        self.r = [real(value).sqrt() for value in self.squares]
        self.product = real(norms[-1]).sqrt()
        assert abs(prod(self.r)-self.product) < D("1e-75")

    def response(self):
        # Signed projections. The two input leaves contribute a factor
        # 1/sqrt(2) to a physical triple product in compressed coordinates.
        f, q, w = self.f, self.q, self.weights
        modes = [list(v) for v in zip(*q)]
        factors = [1/TWO]+[D(1)]*self.d
        positive = D(0)
        for j, u, v in product(range(len(f)), repeat=3):
            triple = sum(b*x*y*z for b, x, y, z in
                         zip(factors, modes[j], modes[u], modes[v]))
            r = f[j]**2
            kernel = (1/(r-(f[u]-f[v])**2)+1/(r-(f[u]+f[v])**2))/2
            gain = real((r+f[u]**2+f[v]**2)*kernel)
            positive -= 2*w[j]*q[-1][j]*w[u]*w[v]*gain*triple
        first = prod(1-x for x in self.nodes)
        second = prod(3+x for x in self.nodes)
        neg = -TWO*self.product*real(1/first-3*(-1)**self.d/second)
        assert neg < 0
        # Pole residue at fixed eigenvectors, denominator 5c-3.
        c = real(self.nodes[0])
        low = [v[0]*w[0].sqrt() for v in q]
        overlap = sum((-1)**i*z**3*b for i, (z, b) in enumerate(zip(low, factors)))
        assert overlap < 0 and all(v > 0 for v in low)
        pole = -w[0]*(3-c)*overlap*low[-1]*((-1)**self.d-4)
        return positive, neg, pole, (5*c-3)*positive


def inspect():
    tests = {}
    for d, case in product(range(2, 9), range(6)):
        path = Path(d, nodes(d, case))
        yes, no, pole, actual = path.response()
        tests[d, case] = path.clock, path.product, yes, no, -no, pole, actual
        print("spectral", d, case, path.clock, "match opposite",
              float(yes), float(no), "residue ratio", float(actual/pole), flush=True)
    return tests


class Dynamics:
    def __init__(self, path, a4, s, t):
        self.d = path.d
        self.a, self.s, self.t = a4/1e4, s, t
        self.T = path.clock*pi/sqrt(2)
        self.delta = self.a**(.5/self.d)
        self.k = [float(r) for r in path.r]
        self.k[0] /= sqrt(2)
        left, right = [2*i/(1+sqrt(1+2*self.a*i)) for i in (s, t)]
        modes = []
        for j, w in enumerate(path.weights):
            site = [(left+right)/sqrt(2)*float(w*row[j]) for row in path.q]
            modes.append([site[0]/sqrt(2)]*2+site[1:])
        modes.append([(left-right)/2, (right-left)/2]+[0.]*self.d)
        self.modes = list(zip(*modes))
        self.freq = [sqrt(2)*float(x) for x in path.f]+[sqrt(2)]
        self.drift = 0.

    def g(self, z):
        k = self.k
        h = [z[0]-k[0]*z[2], z[1]-k[0]*z[2], z[2]-k[0]*(z[0]+z[1])]
        for i in range(1, self.d):
            h[-1] -= k[i]*z[i+2]
            h.append(z[i+2]-k[i]*z[i+1])
        return h

    def base(self, time, rate=False):
        weights = [-u*sin(u*time) if rate else cos(u*time) for u in self.freq]
        return [sum(x*y for x, y in zip(row, weights)) for row in self.modes]

    def accel(self, base, z):
        # Correction W=(x-linear)/a² has zero initial data.
        q = [u+self.a*w for u, w in zip(base, z)]
        a, b, c = self.g(z), self.g(q), self.g([u*u for u in q])
        return [-2*x-2*v*y-(1+self.a*v)*h for v, x, y, h in zip(q, a, b, c)]

    def energy(self, z, speed, base, time):
        y = [u+self.a*w for u, w in zip(base, z)]
        v = [u+self.a*w for u, w in zip(self.base(time, True), speed)]
        f = [(2+self.a*x)*x for x in y]
        total = sum(x*x for x in v)/2+sum(x*y for x, y in zip(f, self.g(f)))/4
        self.drift = max(self.drift, abs(total/2-1))

    def simulate(self, rate):
        time, base = 0., self.base(0.)
        p = [0.]*len(base)
        z = p.copy()
        self.energy(z, p, base, time)
        for shift in (-1, 0, 1):
            end = self.T+shift*self.delta
            steps = ceil((end-time)*rate)
            h = (end-time)/steps
            for i in range(steps):
                mid = self.base(time+(i+.5)*h)
                now = time+(i+1)*h
                a = self.accel(base, z)
                b = self.accel(mid, [x+h*v/2 for x, v in zip(z, p)])
                c = self.accel(mid, [x+h*v/2+h*h*f/4 for x, v, f in zip(z, p, a)])
                base = self.base(now)
                d = self.accel(base, [x+h*v+h*h*f/2 for x, v, f in zip(z, p, b)])
                z = [x+h*v+h*h*(f+g+j)/6 for x, v, f, g, j in zip(z, p, a, b, c)]
                p = [v+h*(f+2*g+2*j+l)/6 for v, f, g, j, l in zip(p, a, b, c, d)]
                if i % (rate//8) == 0 or i == steps-1:
                    self.energy(z, p, base, now)
            time = end
            yield shift, z[-1]+(base[-1]/self.a if shift else 0.)


def controls(rate):
    from math import factorial

    worst = 0.
    rows = {}
    for d, pairs in ((2, [odd(1, 7)]),
                     (3, [(F(7, 13), F(17, 13)), (F(47, 65), F(79, 65))])):
        path = Path(d, pairs)
        yes, no = path.response()[:2]
        factor = float(path.product)*2**d/(sqrt(2)*factorial(2*d))
        print("short clock", d, path.clock, "limits", float(yes), float(no), flush=True)
        for a4, s, t in product((1, 100), (-1, 1), (-1, 1)):
            model = Dynamics(path, a4, s, t)
            for shift, z in model.simulate(rate):
                r = float(yes if s == t else no)
                predicted = r-factor*(s+t)*shift**(2*d)
                reading = z*(2+model.a**2*z)
                rows[d, a4, s, t, shift] = r, predicted, z, reading, int(s*t*reading > 0)
            worst = max(worst, model.drift)
    print("rate", rate, "peak drift", worst, flush=True)
    assert worst < 1e-6
    return rows


def save(name, header, table, first, last, scale):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        for key, row in sorted(table.items()):
            values = [round(y*scale) if first <= i < last else y for i, y in enumerate(row)]
            out.writerow((*key, *values))


if __name__ == "__main__":
    tests = inspect()
    low, high = controls(128), controls(256)
    error = max((abs(x-y)/max(1., abs(y)), key, j, x, y)
                for key in high for j, (x, y) in enumerate(zip(low[key], high[key])))
    print("largest refinement", error)
    assert len(tests) == 42 and len(high) == 48 and error[0] < 1e-5
    save("tests.csv", "d case M product match opposite flip pole actual", tests, 1, 7, 10**12)
    save("controls.csv", "d a4 s t shift limit predicted observed read hit", high, 0, 4, 10**8)
