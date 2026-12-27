"""Independent direct Taylor propagation, with resonant integrals by projection."""

import argparse
import csv
from itertools import product
from math import pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def taylor(y, v, k, a, step):
    # Taylor coefficients of z=(y_physical-1)/a and of G U/a.
    one, two, out = [[x, p] for x, p in zip(y, v)]
    forces = [[], [], []]
    for n in range(15):
        u, w, z = [-2*g[n]-a*sum(g[i]*g[n-i] for i in range(n+1))
                   for g in (one, two, out)]
        for g, acc, coefficient in zip((one, two, out), forces, (u-k*z, w-k*z, z-k*(u+w))):
            acc.append(coefficient)
            value = coefficient+a*sum(g[n-i]*acc[i] for i in range(n+1))
            g.append(value/((n+1)*(n+2)))
    pos, speed = [], []
    for g in (one, two, out):
        x = p = 0.
        for j in reversed(range(1, len(g))):
            x = step*x+g[j]
            p = step*p+j*g[j]
        pos.append(g[0]+step*x)
        speed.append(p)
    return pos, speed


def energy(y, v, k, a):
    b, c, d = [z*(2+a*z) for z in y]
    return .5*sum(p*p for p in v)+((b-k*d)**2+(c-k*d)**2+(1-2*k*k)*d*d)/4


def projected(e, s, t, m):
    k = -e*3*sqrt(2)/10
    hi = (.5, .5, e/sqrt(2))
    lo = (.5, .5, -e/sqrt(2))

    def force(x):
        def g(q):
            return q[0]-k*q[2], q[1]-k*q[2], q[2]-k*(q[0]+q[1])
        return [-u-2*v*w for u, v, w in zip(g([z*z for z in x]), x, g(x))]

    def projection(mode, f):
        return mode[2]*sum(i*j for i, j in zip(mode, f))

    omega = sqrt(.8)
    if s == t:
        def integrand(a, b):
            f = force([s*(p*a+q*b) for p, q in zip(hi, lo)])
            return a*projection(hi, f)+b*projection(lo, f)

        # Only A B² has a nonzero mean among cubic monomials
        # of A=cos(2 theta), B=cos(theta).
        coeff = (integrand(1, 1)+integrand(1, -1))/2-integrand(1, 0)
        return coeff*pi*m/(2*omega)

    d = 2*sqrt(2)/omega
    def integral(n):
        return sum(sin((d+j)*2*pi*m)/(d+j) for j in (n, -n))/(4*omega)

    f = force((s, t, 0.))
    return projection(hi, f)*integral(2)+projection(lo, f)*integral(1)


def trajectory(a5, e, s, t, i, j, count, steps):
    a = a5/100000
    k = -e*3*sqrt(2)/10+i*a/16
    one, two = [2*u/(sqrt(1+2*a*u)+1) for u in (s, t)]
    pos, speed = [one, two, 0.], [0.]*3
    peak = abs(energy(pos, speed, k, a)/2-1)
    ff = sqrt(2-2*sqrt(2)*k*e)
    fs = sqrt(2+2*sqrt(2)*k*e)
    for m in range(1, count+1):
        dt = (pi*sqrt(5)+(j*a/16 if m == 1 else 0.))/steps
        for _ in range(steps):
            pos, speed = taylor(pos, speed, k, a, dt)
            peak = max(peak, abs(energy(pos, speed, k, a)/2-1))
        moment = m*pi*sqrt(5)+j*a/16
        q = e*(one+two)/(2*sqrt(2))
        linear = 0. if i == j == 0 else q*(fs*sin(fs*moment)-ff*sin(ff*moment))/a
        offset = (s+t)*(m*pi*sqrt(5)*i-3*e*sqrt(2)*j/5)/16
        result = projected(e, s, t, m)+offset
        velocity = speed[2]/a
        intensity = -2*(1+a*pos[2])*velocity
        signed = -s*t*intensity
        yield m, peak, (pos[2], velocity, linear, result, intensity, signed,
                        int(signed > 0), int(signed > 1/8))


def solve(rate, details):
    cases, controls = {}, {}
    drift = 0.
    for e, a5, s, t in product((1, -1), (1, 10, 100, 1000, 5000, 10000), (-1, 1), (-1, 1)):
        for m, value, result in trajectory(a5, e, s, t, 0, 0, 8, rate):
            cases[a5, e, s, t, m] = result
            drift = max(drift, value)
    for a5, s, t, axis, shift in product((1, 1000), (-1, 1), (-1, 1),
                                         (0, 1), (-4, -2, -1, 1, 2, 4)):
        i, j = (0, 8*shift) if axis else (shift, 0)
        for m, value, result in trajectory(a5, 1, s, t, i, j, 2, rate):
            controls[a5, s, t, m, i, j] = result
            drift = max(drift, value)
    if details:
        print("rate", rate, "peak drift", drift, flush=True)
    assert len(cases) == 384 and len(controls) == 192 and drift < 1e-6
    return cases, controls


def verify(name, header, width, a, b, verbose):
    change, gap = (0.,), (0.,)
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == (header+" position velocity linear predicted read margin hit safe").split()
        for key, raw in zip(sorted(b), reader, strict=True):
            assert tuple(map(int, raw[:width])) == key
            for j, (x, y, v) in enumerate(zip(a[key], b[key], raw[width:], strict=True)):
                if j >= 6:
                    assert x == y == int(v), (key, j, x, y, v)
                else:
                    denom = max(1., abs(y))
                    change = max(change, (abs(x-y)/denom, key, j, x, y))
                    gap = max(gap, (abs(y-int(v)*1e-9)/denom, key, j, y, int(v)*1e-9))
    if verbose:
        print(name, "refinement", change, "cross", gap, flush=True)
    assert max(change[0], gap[0]) < 1e-6


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verbose = parser.parse_args().details
    p, q = solve(64, verbose)
    r, s = solve(128, verbose)
    verify("tests.csv", "a5 e s t m", 5, p, r, verbose)
    verify("controls.csv", "a5 s t m alpha16 beta16", 6, q, s, verbose)
    print("611 verified 384 equal-energy returns and 192 stress cases")
