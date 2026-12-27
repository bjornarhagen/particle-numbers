"""Exact Lamé thresholds plus a direct physical-time variational integration."""

import csv
from fractions import Fraction as Q
from math import pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RINGS = ((8, 2), (96, 12), (192, 23))
PARAMETERS = (5, 10, 20, 50, 75, 80, 95)
SCALE = 10**12


def atan_inverse(q):
    # Alternating series, first 24 terms then the first omitted term.
    a = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(24))
    return a, a+Q(1, 49*q**49)


def circle():
    a, b = atan_inverse(5)
    c, d = atan_inverse(239)
    return 16*a-4*d, 16*b-4*c


def branch(length, n, j):
    lo, hi = ((2*j*p/length)**2 for p in circle())

    def value(m, x):
        if n == 2:
            return 3*m*m-4*(2-m)**2*x*(1+x)
        return 12*m-9-4*(2-m)*(5-4*m)*x-4*(2-m)**2*x*x

    def kind(m):
        if n == 2 and j == 0:
            return 2
        if value(m, hi) > 0:
            return 1
        if value(m, lo) < 0:
            return 0
        assert value(m, hi) == value(m, lo) == 0
        return 2
    return kind


def bracket(kind):
    if kind(Q(1)) != 1:
        return -1, -1
    a, b = 0, SCALE
    while b-a > 1:
        c = (a+b)//2
        event = kind(Q(c, SCALE))
        if event == 2:
            return c, c
        if event == 1:
            b = c
        else:
            a = c
    return a, b


def orbit(m, steps=4096):
    a, b = 1., sqrt(1-m)
    for _ in range(10):
        a, b = (a+b)/2, sqrt(a*b)
    period = pi*sqrt(2*(2-m))/a
    dt = period/steps
    first = q = sqrt(2/(2-m))
    p = 0.
    coefficients = []
    for _ in range(steps):
        k = .5*q*(1-q*q)
        r, u = q+dt*p/2, p+dt*k/2
        l = .5*r*(1-r*r)
        s, v = q+dt*u/2, p+dt*l/2
        t = .5*s*(1-s*s)
        w, z = q+dt*v, p+dt*t
        last = .5*w*(1-w*w)
        coefficients.append((q*q, r*r, s*s, w*w))
        q += dt*(p+2*u+2*v+z)/6
        p += dt*(k+2*l+2*t+last)/6
    print("m", m, "period", period, "orbit error", abs(q-first)+abs(p))
    assert abs(q-first)+abs(p) < 1e-8
    return period, coefficients


def matrix(length, n, j, period, orbit_values):
    dt = period/len(orbit_values)
    base = .5-(2*pi*j/length)**2
    slope = 1.5 if n == 2 else 3.

    def advance(x, p):
        for a, b, c, d in orbit_values:
            k = (base-slope*a)*x
            u = p+dt*k/2
            l = (base-slope*b)*(x+dt*p/2)
            v = p+dt*l/2
            t = (base-slope*c)*(x+dt*u/2)
            z = p+dt*t
            last = (base-slope*d)*(x+dt*v)
            x += dt*(p+2*u+2*v+z)/6
            p += dt*(k+2*l+2*t+last)/6
        return x, p

    a, c = advance(1., 0.)
    b, d = advance(0., 1.)
    return a+d, a*d-b*c


def data():
    tests, controls = [], []
    waves = {m: orbit(m/100) for m in PARAMETERS}
    for length, last in RINGS:
        modes = {}
        for n in (2, 3):
            for j in range(last+1):
                modes[n, j] = branch(length, n, j)
                controls.append((length, n, j, *bracket(modes[n, j])))
        for m, (period, coeff) in waves.items():
            growing = {2: [], 3: []}
            for (n, j), status in modes.items():
                label = status(Q(m, 100))
                if label == 1:
                    growing[n].append(j)
                trace, det = matrix(length, n, j, period, coeff)
                tests.append((length, m, n, j, label, *(round(x*10**9)
                              for x in (period, trace, det))))
            print("L m100", length, m, "growing indices", growing, flush=True)
    return tests, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    print(name, len(rows), rows[0], rows[-1])


if __name__ == "__main__":
    results, thresholds = data()
    save("tests.csv", "L m100 n j kind period trace determinant", results)
    save("controls.csv", "L n j lower upper", thresholds)
