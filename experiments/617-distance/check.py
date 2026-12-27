"""Inverse from the endpoint resolvent. Forced displacement and full Taylor replay."""

import argparse
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil, factorial, lcm, pi, sqrt
from pathlib import Path

getcontext().prec = 78
ROOT = Path(__file__).resolve().parent
TWO = D(2).sqrt()


def measure(d, option):
    # The rational convergents after 1/6 obey u -> 1/(6+u).
    x = F(1, 6)
    series = []
    for _ in range(5):
        series.append(x)
        x = 1/(6+x)
    top = [F(1, 7), series[1], series[3], series[0], series[2], series[4]][option]
    slopes = [top]+[F(1, 18+2*j) for j in range(2, (d+1)//2+1)]
    return [4*x*(1-x*x)/(1+x*x)**2 for x in slopes]


def roots_poly(points):
    coefficients = [F(1)]
    for x in points:
        result = [F(0), *coefficients]
        for j, a in enumerate(coefficients):
            result[j] -= x*a
        coefficients = result
    return coefficients


def real(f):
    return D(f.numerator)/f.denominator


def ratio(x):
    from math import isqrt
    t = F(isqrt(x.numerator), isqrt(x.denominator))
    assert t**2 == x and t.numerator % 2 and t.denominator % 2
    return t


class Jacobi:
    def __init__(self, d, shifts):
        self.d = d
        self.shifts = shifts
        self.points = xs = shifts+[-x for x in shifts]
        if d % 2 == 0:
            xs.append(F(0))
        assert len(xs) == d+1
        # det(zI-J) and the corresponding first principal cofactor.
        current = roots_poly(xs)
        tail = [F(0)]*(d+1)
        for i, x in enumerate(xs):
            w = F(99, 200) if abs(x) == shifts[0] else F(1, 100*(d-1))
            p = roots_poly(xs[:i]+xs[i+1:])
            for j, v in enumerate(p):
                tail[j] += w*v
        self.links = []
        for j in range(d):
            next_poly = [x-y for x, y in zip([F(0)]+tail, current, strict=True)]
            assert next_poly[-2:] == [0, 0]
            squared = next_poly[-3]
            assert squared > 0
            self.links.append(real(squared).sqrt())
            current, tail = tail, [u/squared for u in next_poly[:-2]]
        assert current == [0, 1] and tail == [1]
        self.tone = [ratio(1-x) for x in xs]
        self.clock = lcm(*(v.denominator for v in self.tone))

    def adjacent(self, y):
        w = [D(0)]*len(y)
        for j, a in enumerate(self.links):
            w[j] += a*y[j+1]
            w[j+1] += a*y[j]
        return w

    def project(self, site):
        # Apply the Lagrange polynomial of the desired spectral
        # node to the endpoint vector, multiplied by sqrt(2).
        v = [TWO]+[D(0)]*self.d
        for i, x in enumerate(self.points):
            if i != site:
                y = self.adjacent(v)
                v = [(a-real(x)*b)/real(self.points[site]-x) for a, b in zip(y, v)]
        return v

    def force(self, left, right):
        def g(x):
            return [u-v for u, v in zip(x, self.adjacent(x))]

        pair = [x*y for x, y in zip(left, right)]
        pair[0] /= TWO
        fx, fy = g(left), g(right)
        radial = g(pair)
        mixed = [x*v+y*u for x, y, u, v in zip(left, right, fx, fy)]
        mixed[0] /= TWO
        return [-u-v for u, v in zip(radial, mixed)]

    def forced(self, frequencies, rhs):
        # Dynamic stiffness solve on the path. The cosine difference
        # between the even force and the reversed modes is 2.
        answer = D(0)
        a, b = frequencies
        for h in (a+b, a-b):
            diag = real(1-h*h)
            rows = [[D(0)]*len(rhs)+[x] for x in rhs]
            for j, row in enumerate(rows):
                row[j] = diag
                if j:
                    row[j-1] = rows[j-1][j] = -self.links[j-1]
            for i in range(len(rows)):
                lead = max(range(i, len(rows)), key=lambda l: abs(rows[l][i]))
                rows[i], rows[lead] = rows[lead], rows[i]
                pivot = rows[i][i]
                assert pivot
                for j in range(i+1, len(rows)):
                    if rows[j][i]:
                        f = rows[j][i]/pivot
                        rows[j] = [x-f*y for x, y in zip(rows[j], rows[i])]
            for j in reversed(range(len(rows))):
                rows[j][-1] = (rows[j][-1]-sum(rows[j][k]*rows[k][-1]
                                  for k in range(j+1, len(rows))))/rows[j][j]
            answer += rows[-1][-1]/2
        return answer

    def values(self):
        z = [self.project(i) for i in range(len(self.points))]
        same = D(0)
        for i, j in combinations_with_replacement(range(len(z)), 2):
            f = self.force(z[i], z[j])
            same += (1 if i == j else 2)*self.forced((self.tone[i], self.tone[j]), f)
        # Opposite inputs have no symmetric linear component.
        source = [-3*TWO, self.links[0]*TWO]+[D(0)]*(self.d-1)
        opposed = self.forced((F(1), F(1)), source)
        self.last = self.links[-1]
        self.links[-1] *= -1
        switched = self.forced((F(1), F(1)), source)
        self.links[-1] = D(0)
        assert not self.forced((F(1), F(1)), source)
        self.links[-1] = self.last
        assert abs(opposed+switched) < D("1e-50") and opposed < 0

        def output(v, f):
            return v[-1]*sum(x*g for x, g in zip(v, f))/sum(x*x for x in v)

        l, h = z[0], z[len(self.shifts)]
        pole = (output(h, self.force(l, l))-4*output(l, self.force(h, l)))/2
        size = D(1)
        for r in self.links:
            size *= r
        return size, same, opposed, switched, pole, real(5*self.shifts[0]-3)*same


def tests(details):
    worst = D(0)
    with (ROOT/"tests.csv").open(newline="") as file:
        rows = csv.reader(file)
        assert next(rows) == "d case M product match opposite flip pole actual".split()
        for (d, option), line in zip(product(range(2, 9), range(6)), rows, strict=True):
            model = Jacobi(d, measure(d, option))
            assert tuple(map(int, line[:3])) == (d, option, model.clock)
            values = model.values()
            for x, raw in zip(values, line[3:], strict=True):
                y = D(raw)/10**12
                diff = abs(x-y)/max(1, abs(x))
                worst = max(worst, diff)
                assert (y > 0) == (x > 0) and (y < 0) == (x < 0), (line, x, raw)
            if details and option in (2, 5):
                print("distance", d, "case", option, "residue ratio", float(values[-1]/values[-2]))
    if details:
        print("tests.csv cross", worst, flush=True)
    assert worst < D("1e-10")


def apply(y, links):
    z = y.copy()
    for i, j, k in links:
        z[i] -= k*y[j]
        z[j] -= k*y[i]
    return z


def advance(z, vel, links, a, step):
    fields = [[x, v] for x, v in zip(z, vel)]
    forcing = [[] for _ in z]
    for n in range(15):
        u = [-2*x[n]-a*sum(x[k]*x[n-k] for k in range(n+1)) for x in fields]
        for p, q, f in zip(fields, forcing, apply(u, links)):
            q.append(f)
            p.append((f+a*sum(q[i]*p[n-i] for i in range(n+1)))/((n+1)*(n+2)))
    out, speed = [], []
    for h in fields:
        val, slope = 0., 0.
        for j in range(16, 0, -1):
            val = h[j]+step*val
            slope = j*h[j]+step*slope
        out.append(h[0]+step*val)
        speed.append(slope)
    return out, speed


def direct(rate, details):
    rows = {}
    drift = 0.
    for d, shifts in [(2, [F(336, 625)]), (3, [F(120, 169), 1-F(47**2, 65**2)])]:
        model = Jacobi(d, shifts)
        gain, same, other = model.values()[:3]
        links = [(i, 2, float(model.links[0]/TWO)) for i in range(2)]
        links.extend((j+1, j+2, float(model.links[j])) for j in range(1, d))
        for code, s, t in product((1, 100), (-1, 1), (-1, 1)):
            a = code/10000
            z = [2*x/(1+sqrt(1+2*a*x)) for x in (s, t)]+[0.]*d
            vel = [0.]*len(z)
            r = float(same if s == t else other)
            power = [s, t]+[0.]*d
            for _ in range(d):
                power = apply(power, links)
            correction = -(-2)**d*power[-1]/factorial(2*d)
            elapsed = 0.
            for shift in (-1, 0, 1):
                end = model.clock*pi/sqrt(2)+shift*a**(.5/d)
                count = ceil((end-elapsed)*rate)
                step = (end-elapsed)/count
                for _ in range(count):
                    z, vel = advance(z, vel, links, a, step)
                    u = [x*(2+a*x) for x in z]
                    energy = .5*sum(v*v for v in vel)+.25*sum(x*y for x, y in zip(u, apply(u, links)))
                    drift = max(drift, abs(energy/2-1))
                elapsed = end
                x = z[-1]/a
                read = 2*x+z[-1]**2
                rows[d, code, s, t, shift] = (r, r+correction*abs(shift), x, read, int(s*t*read > 0))
    if details:
        print(rate, "peak energy drift", drift, flush=True)
    assert drift < 1e-6 and len(rows) == 48
    return rows


def controls(details):
    low = direct(8, details)
    high = direct(16, details)
    change, gap = (0.,), (0.,)
    with (ROOT/"controls.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == "d a4 s t shift limit predicted observed read hit".split()
        for key, row in zip(sorted(high), reader, strict=True):
            assert key == tuple(map(int, row[:5]))
            assert low[key][-1] == high[key][-1] == int(row[-1])
            for x, y, z in zip(low[key][:-1], high[key][:-1], row[5:-1], strict=True):
                factor = max(1., abs(y))
                change = max(change, (abs(y-x)/factor, key, x, y))
                gap = max(gap, (abs(y-int(z)/1e8)/factor, key, y, int(z)/1e8))
    if details:
        print("controls.csv refinement", change, "cross", gap, flush=True)
    assert max(change[0], gap[0]) < 1e-5


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    tests(args.details)
    controls(args.details)
    print("617 verified 42 spectral designs and 48 direct checks")
