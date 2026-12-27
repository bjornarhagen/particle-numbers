"""Rotating mean and transverse modes via Chebyshev interpolation on half laps."""

import argparse
import csv
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def weights(size):
    cheb = np.polynomial.chebyshev
    x = -np.cos(np.pi*np.arange(size)/(size-1))
    basis = cheb.chebvander(x, size-1)
    integrals = cheb.chebint(np.eye(size), lbnd=-1, axis=0)
    rule = .5*np.pi*(cheb.chebvander(x, size)@integrals@np.linalg.inv(basis))
    t = .5*np.pi*(x+1)
    assert np.max(abs(rule.sum(axis=1)-t)) < 1e-12
    for shift in (0., np.pi):
        phases = np.exp(1j*np.outer([2, 1, 1], t+shift))
        kernel = -1j*rule*phases[:, None, :].conj()
        kernel[0] /= 2
        yield phases[:, :, None], kernel.real.copy(), kernel.imag.copy()


def forcing(m, r, p, a):
    m2, p2, r2 = m*m, p*p, r*r
    mean = -6*m2-2*r2-6*p2-a*(2*m*(m2+r2+3*p2)+p*(r2-p2))
    odd = -3*r*(2*m+p)-1.5*a*r*(2*m2+2*m*p+r2+3*p2)
    even = -6*m*p-.5*r2+1.5*p2-.5*a*(p*(6*m2-3*m*p+9*p2)+(m+3*p)*r2)
    return np.array([mean, odd, even])


def energy(state, a):
    m, r, p = state.real
    quadratic = np.array([6, 1, 3])@(abs(state)**2)
    cubic = 6*m*(m*m+r*r+3*p*p)+3*p*(r*r-p*p)
    q2 = np.array([m+r+p, m-r+p, m-2*p])**2
    return quadratic+a*cubic+(a*a/8)*((q2**2).sum(axis=0)+q2.sum(axis=0)**2)


def timeline(keys):
    n, mu, nu = np.array(keys).T
    a = 1/(4*np.pi*n)
    state = np.array([mu*a/32, np.ones_like(a), -1j*a*nu/32])
    path = [state]
    start = energy(state, a)
    rules = list(weights(38))
    worst = 0.
    for lap in range(1, 72*max(n)+1):
        for phase, real, imag in rules:
            init = state[:, None, :]
            y = init
            for _ in range(30):
                rhs = forcing(*(y*phase).real, a)
                updated = init+a*((real@rhs)+1j*(imag@rhs))
                if np.max(abs(updated-y)) < 5e-14:
                    break
                y = updated
            else:
                raise AssertionError(("iteration", lap))
            state = np.where(lap <= 72*n, updated[:, -1], state)
        path.append(state)
        worst = max(worst, float(np.max(abs(energy(state, a)/start-1))))
    assert worst < 1e-8
    return np.array(path), worst


def replay(key, path):
    n, mu, nu = key
    gamma = math.sqrt(3/8)
    scale = 2*n
    z, w, p = path[:36*scale+1].T

    def at(y, time):
        index = math.floor(time*scale)
        fraction = time*scale-index
        if fraction == 0:
            return y[index]
        return (1-fraction)*y[index]+fraction*y[index+1]

    def event(y):
        if y[n] >= 0:
            return .5
        for i in range(n, len(y)-1):
            if y[i] < 0 <= y[i+1]:
                return (i-y[i]/(y[i+1]-y[i]))/scale
        return -1

    center = event(-2*z.imag)
    output = event(2*(p.imag-z.imag))
    rw = at(w, center).imag if center > 0 else 0
    rp = at(p, center).imag if center > 0 else 0
    odd = gamma*(mu/32+5/32)
    even = -nu/64
    size = math.hypot(odd, math.sqrt(3)*even)
    if size:
        target = math.log(8*math.pi*n/size)/gamma
        error = max(abs(at(w, target)-1j*odd/size), abs(at(p, target)-1j*even/size),
                    abs(at(z, target)))
    else:
        target = error = -1
    return target, center, output, rw, rp, error


def rows(file):
    with (ROOT/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == "N mu32 nu32 prediction mean receiver W P error".split()
        values = [tuple(map(int, line)) for line in reader]
    assert len(values) == 15 and all(len(row) == 9 for row in values)
    return values


def coefficients():
    # Positive-frequency pairs (k, weight, derivative, conjugate derivative)
    # of the cubic Hamiltonian, for the two coordinate-axis endpoints.
    first = [(2, 3, Q(3, 2), 0), (4, 3, Q(3, 4), 0),
             (1, 3, Q(3, 4), Q(3, 8)), (3, 3, Q(3, 8), 0)]
    last = [(2, 3, Q(9, 2), Q(9, 4)), (6, 3, Q(9, 4), 0)]

    def correction(modes):
        return sum((v*v-u*u)/(weight*k) for k, weight, u, v in modes)
    start = Q(9, 32)+correction(first)
    end = (Q(9, 16)+correction(last))/36
    shift = sum((u-v)/(weight*k) for k, weight, u, v in first[:2])
    assert (start, end, shift) == (Q(-19, 64), Q(-1, 16), Q(5, 16))
    assert shift+Q(2, 3)*(start-end) == Q(5, 32)


def verify(details):
    coefficients()
    data = rows("tests.csv")+rows("controls.csv")
    counts = [4, 8, 16, 32, 64]
    keys = [(n, u, 0) for n in counts for u in (-10, 0, 5)]
    keys += [(n, -5, v) for n in counts for v in (-1, 0, 1)]
    assert [row[:3] for row in data] == keys
    paths, drift = timeline(keys)
    difference = 0
    for j, key in enumerate(keys):
        expected = replay(key, paths[:, :, j])
        seen = [x/10**8 for x in data[j][3:]]
        discrepancy = max(abs(x-y) for x, y in zip(seen, expected, strict=True))
        difference = max(difference, discrepancy)
        if details and (key[0] == 64 or key[1:] in ((0, 0), (-5, 0))):
            print(key, "prediction, mean, receiver, W, P, error", *seen)
    if details:
        print("Relative drift", drift, "maximum discrepancy", difference)
    assert difference < 1e-5, difference
    print("613 verified 15 launches and 15 cancellation or velocity controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
