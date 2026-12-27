"""One Lie exponential on mixed degrees, plus independent rotating integration."""

import argparse
import csv
import math
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PAIR = [(0, 1), (2, 3), (4, 5)]


def energy_polynomial():
    # Expand the homogeneous polynomials in m,r,p with binomial coefficients.
    from itertools import product

    terms = [(6, 3, 0, 0), (6, 1, 2, 0), (18, 1, 0, 2),
             (3, 0, 2, 1), (-3, 0, 0, 3),
             (Q(3, 2), 4, 0, 0), (3, 2, 2, 0), (9, 2, 0, 2),
             (3, 1, 2, 1), (-3, 1, 0, 3),
             (Q(3, 4), 0, 4, 0), (Q(9, 2), 0, 2, 2), (Q(27, 4), 0, 0, 4)]
    h = {(1, 1, 0, 0, 0, 0): Q(6), (0, 0, 1, 1, 0, 0): Q(1),
         (0, 0, 0, 0, 1, 1): Q(3)}
    for coeff, m, r, p in terms:
        for j, k, l in product(range(m+1), range(r+1), range(p+1)):
            x = math.comb(m, j)*math.comb(r, k)*math.comb(p, l)
            h[j, m-j, k, r-k, l, p-l] = coeff*Q(x, 2**(m+r+p))
    return h


def bracket(f, g):
    h = defaultdict(int)
    for i, x in f.items():
        for j, y in g.items():
            if sum(i)+sum(j) > 8:
                continue
            for l, r in PAIR:
                scale = i[l]*j[r]-i[r]*j[l]
                if scale:
                    k = list(map(int.__add__, i, j))
                    k[l] -= 1
                    k[r] -= 1
                    h[tuple(k)] += x*y*Q(scale, 1 if l == 2 else 3)
    return {k: x for k, x in h.items() if x}


def change(f, g, sign):
    result = defaultdict(int, f)
    for order in range(1, 5):
        f = bracket(f, g)
        for k, x in f.items():
            result[k] += x*Q(sign**order, math.factorial(order))
    return {k: x for k, x in result.items() if x}


def certificate():
    def frequency(i):
        return sum((i[x]-i[y])*(2 if x == 0 else 1) for x, y in PAIR)

    original = energy_polynomial()
    g = {}
    for degree in range(3, 7):
        current = change(original, g, 1)
        for i, x in current.items():
            if sum(i) == degree and frequency(i):
                g[i] = x/frequency(i)
    normalized = change(original, g, 1)
    assert all(not frequency(i) for i in normalized)
    angular = {(0, 0, 1, 0, 0, 1): 1, (0, 0, 0, 1, 1, 0): -1}
    for degree in (3, 4, 5):
        assert not bracket({i: x for i, x in normalized.items() if sum(i) == degree},
                           angular)

    # Subtract the pure-mean energy polynomial evaluated at equal action.
    excess = defaultdict(int, normalized)
    for power in range(1, 4):
        coeff = normalized[power, power, 0, 0, 0, 0]/6**power
        for j in range(power+1):
            for k in range(power-j+1):
                l = power-j-k
                factor = math.comb(power, j)*math.comb(power-j, k)
                excess[j, j, k, k, l, l] -= coeff*factor*6**j*3**l
    raw = change(excess, g, -1)
    result = [Q(0)]*5
    for i, x in raw.items():
        degree = sum(i)-2+i[0]+i[1]
        if degree <= 4 and i[4]+i[5] == 0:
            result[degree] += x*Q(-5, 32)**(i[0]+i[1])
    assert not any(result[:4])
    return result[-1]


def quadrature(nodes):
    cheb = np.polynomial.chebyshev
    x = -np.cos(np.pi*np.arange(nodes)/(nodes-1))
    basis = cheb.chebvander(x, nodes-1)
    integrals = cheb.chebint(np.eye(nodes), lbnd=-1, axis=0)
    matrix = .5*np.pi*(cheb.chebvander(x, nodes)@integrals@np.linalg.inv(basis))
    for half in (0, 1):
        phase = np.exp(1j*np.outer([2, 1, 1], np.pi*((x+1)/2+half)))
        weight = -1j*matrix*phase[:, None, :].conj()
        weight[0] /= 2
        yield phase[:, :, None], weight.real.copy(), weight.imag.copy()


def force(m, r, p, a):
    m2, r2, p2 = m*m, r*r, p*p
    first = -6*m2-2*r2-6*p2-a*(2*m*(m2+r2+3*p2)+p*(r2-p2))
    odd = -3*r*(2*m+p)-1.5*a*r*(2*m2+2*m*p+r2+3*p2)
    even = -6*m*p-.5*r2+1.5*p2-.5*a*(p*(6*m2-3*m*p+9*p2)+(m+3*p)*r2)
    return np.array([first, odd, even])


def energy(y, a):
    m, r, p = y.real
    linear = np.array([6, 1, 3])@(abs(y)**2)
    cubic = 6*m*(m*m+r*r+3*p*p)+3*p*(r*r-p*p)
    q2 = np.array([m+r+p, m-r+p, m-2*p])**2
    return linear+a*cubic+(a*a/8)*((q2**2).sum(axis=0)+q2.sum(axis=0)**2)


def replay(n, b, c):
    a = 1/(4*np.pi*n)
    y = np.array([a*(-5/32+a*a*b), np.ones_like(a), -1j*c*a**3])
    start = energy(y, a)
    rules = list(quadrature(40))
    path = [y]
    worst = 0.
    for lap in range(1, 88*max(n)+1):
        for phase, real, imag in rules:
            initial = y[:, None, :]
            old = initial
            for _ in range(22):
                f = force(*(old*phase).real, a)
                new = initial+a*((real@f)+1j*(imag@f))
                if np.max(abs(new-old)) < 4e-15:
                    break
                old = new
            else:
                raise AssertionError(("iteration", lap))
            y = np.where(lap <= 88*n, new[:, -1], y)
        path.append(y)
        worst = max(worst, float(np.max(abs(energy(y, a)/start-1))))
    assert worst < 1e-8
    return np.array(path), worst


def extract(n, b, c, path, coefficient):
    gamma = math.sqrt(3/8)
    z, w, p = path[:88*n+1].T

    def event(y):
        if y[n] >= 0:
            return .5
        for j in range(n, len(y)-1):
            if y[j] < 0 <= y[j+1]:
                return (j-y[j]/(y[j+1]-y[j]))/(2*n)
        return -1

    def interpolate(y, tau):
        x = tau*2*n
        j = math.floor(x)
        if j == x:
            return y[j]
        return y[j]+(x-j)*(y[j+1]-y[j])

    center = event(-2*z.imag)
    reading = event(2*(p.imag-z.imag))
    odd = gamma*(float(coefficient*Q(2, 3))+b)
    even = -c/2
    size = math.hypot(odd, math.sqrt(3)*even)
    target = math.log(2*(4*math.pi*n)**3/size)/gamma
    error = max(abs(interpolate(z, target)), abs(interpolate(w, target)-1j*odd/size),
                abs(interpolate(p, target)-1j*even/size))
    iw = interpolate(w, center).imag if center > 0 else 0.
    ip = interpolate(p, center).imag if center > 0 else 0.
    return b, target, center, reading, iw, ip, error


def read(name):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == "N code b prediction mean receiver W P error".split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == 15 and all(len(row) == 9 for row in rows)
    return rows


def verify(details):
    coefficient = certificate()
    print("Independent Lambda", coefficient, flush=True)
    rows = read("tests.csv")+read("controls.csv")
    keys = [(n, k) for n in (8, 16, 32, 64, 128) for k in (-1, 0, 1)]
    assert [row[:2] for row in rows] == keys*2
    initial = [(n, k/2, 0.) for n, k in keys]
    for n, k in keys:
        step = 1/(4*math.pi*n)
        exact = -5*step**2/32
        quantized = math.ldexp(round(math.ldexp(exact, 42)), -42)
        initial.append((n, 0. if k else (quantized-exact)/step**4, k/8))
    path, drift = replay(*(np.array(axis) for axis in zip(*initial, strict=True)))
    gaps = []
    for j, key in enumerate(initial):
        expected = extract(*key, path[:, :, j], coefficient)
        stored = [x/10**7 for x in rows[j][2:]]
        gap = max(abs(x-y) for x, y in zip(expected, stored, strict=True))
        gaps.append(gap)
        if details and key[0] >= 64:
            print(key, "expected", *expected, "gap", gap)
    print("Relative drift", drift, "maximum discrepancy", max(gaps))
    assert max(gaps) < .01
    print("615 verified the normal form, 15 tuned launches and 15 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
