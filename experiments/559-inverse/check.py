"""Direct projections and circular sector tests, with independent collision formulas."""

import argparse
import csv
from cmath import rect
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def signal(m):
    terms = []
    for j in range(m//2):
        index = (3+5*j) % m + m*((j*(17+29*j)-1) % 1024)
        coeff = rect((m+2*j)/m**2, 2*pi*((7*j**2+1) % 17)/17)
        terms.append((index, coeff))
    return dict(terms)


def raw(m, r, steps, fields, beta, limit, p, case, kernel):
    base = next(iter(fields))
    samples, errors = [], []
    for level in range(steps+1):
        sign = 1 if case == 1 else -1 if case == 2 else (-1)**level
        drift = sign*beta if level and case else 0.
        mod = m*r**level

        def phase(index):
            angle = (2*pi*(index % mod)/mod) if level else 0.
            return rect(1., angle+drift)

        folded = np.zeros(m, dtype=complex)
        for label, val in fields.items():
            folded[label % m] = val*phase(label)
        ideal = kernel @ folded
        if case in (1, 2):
            # cos δ exp(iδ) = 1 − sin² δ + i cos δ sin δ
            sine = sign*(1 if level else -1)*.99*limit*m
            folded[base % m] *= 1-sine*sine+1j*sine*sqrt(1-sine*sine)
        if case == 3:
            # An alternating jitter mixes each residue with its opposite.
            folded.fill(0)
            for n, val in fields.items():
                z = val*phase(n)
                angle = n*((-1)**level)*.49*limit/(1024*m)
                folded[n % m] += z*cos(angle)
                folded[(n+m//2) % m] += 1j*z*sin(angle)
        if case == 5:
            folded[(base+1) % m] += .48*limit*phase(base+1)
        y = kernel @ folded
        if case == 4:
            unit = 2**(-p)
            y = unit*((y.real/unit+.5)//1 + 1j*((y.imag/unit+.5)//1))
        elif case in (3, 5):
            eps = limit*(50 if case == 3 else 51)/100
            y += np.array([rect(eps, 2*pi*((i*i+5*i*level+level**2) % 19)/19)
                           for i in range(m)])
        samples.append(y)
        errors.append(float(max(abs(ideal-y))))
    assert max(errors) < limit+1e-11
    return np.array(samples), max(errors)


def estimate(y, kernel, r):
    m = len(kernel)
    bins = (y @ kernel.conjugate().T)/m
    choices = np.flatnonzero(abs(bins[0]) > .5/m)
    labels = choices.copy()
    stride = m
    for band in bins[1:]:
        options = labels[:, None]+stride*np.arange(r)
        stride *= r
        phases = np.exp(2j*pi*options/stride)
        # Nearest direction maximizes the real inner product.
        matches = (band[choices]*bins[0, choices].conjugate())[:, None]*phases.conjugate()
        indexes = matches.real.argmax(axis=1)
        labels = options[np.arange(len(choices)), indexes]
    return {int(n): bins[0, i] for i, n in zip(choices, labels, strict=True)}


def record(m, r, steps, g, beta, limit, p, case, kernel):
    truth = signal(m)
    y, eta = raw(m, r, steps, truth, beta, limit, p, case, kernel)
    recovered = estimate(y, kernel, r)
    assert truth.keys() == recovered.keys()
    error = sqrt(sum(abs(c-recovered[j])**2 for j, c in truth.items()))
    assert error <= eta+1e-11
    whole = sqrt(error**2+(.48*limit)**2) if case == 5 else error
    sites = m*(steps+1)
    return (m, r, g, case, sites, p, sites*(4+2*p), len(truth), 0,
            round(limit*1e10), round(error*1e10), round(whole*1e10))


def check(name, columns, expected, exact):
    with (ROOT/name).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == columns.split()
        actual = [tuple(map(int, row)) for row in rows]
    largest = 0
    for saved, target in zip(actual, expected, strict=True):
        assert saved[:exact] == target[:exact], (saved, target)
        for a, b in zip(saved[exact:], target[exact:], strict=True):
            largest = max(abs(a-b), largest)
            assert abs(a-b) <= 1, (saved, target)
    print(name, len(actual), "max last-place error", largest)


def verify(verbose):
    tests, controls = [], []
    for m in (16, 64, 256):
        j = np.arange(m)
        kernel = np.exp(2j*pi*((j[:, None]*j) % m)/m)
        for bits in (1, 2, 5, 10):
            r, steps = 2**bits, 10//bits
            for g in (0, 1):
                beta = pi*g/(4*r)
                radius = sin((4-g)*pi/(8*r))/m
                limit = min(.5/m, radius)
                p = 0
                while 2**(-p)/sqrt(2) >= limit:
                    p += 1
                for case in range(6):
                    row = record(m, r, steps, g, beta, limit, p, case, kernel)
                    tests.append(row)
                if verbose:
                    print(m, r, g, "limit", limit, "sites, p, bits", row[4:7])
                # At the final measured offset, the n, n+N/r phase
                # separation is 2π/r. Earlier offsets coincide.
                # For code 4 the phase ratio across the four coefficients
                # is a fourth root of unity other than 1.
                for level in range(steps+1):
                    stride = r**(steps-level) if level else 0
                    if level != steps:
                        assert stride % r == 0
                    assert (1+stride) % 4
                for code, (size, gap) in enumerate(((.5/m, 1/m), (radius, sqrt(2)/m),
                                                      (0, sqrt(2)/m), (0, 2/m)), 1):
                    controls.append((m, r, g, code, round(size*1e10), round(gap*1e10)))
    assert len(tests) == 144 and len(controls) == 96
    check("tests.csv", "M r g case sites p bits found wrong T strong total", tests, 9)
    check("controls.csv", "M r g code radius full", controls, 4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
