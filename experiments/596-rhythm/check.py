"""Independent radical comparisons and an elliptic-angle Magnus integration."""

import argparse
import csv
from fractions import Fraction as Q
from math import cos, cosh, isqrt, pi, sin, sinh, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RINGS = {8: 3, 96: 13, 192: 24}


def read(name, header, length):
    with (HERE/name).open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == header.split()
        rows = [tuple(map(int, row)) for row in data]
    assert len(rows) == length and all(len(row) == len(header.split()) for row in rows)
    return rows


def trig():
    # pi/4 = atan(1/2) + atan(1/3).
    series = sum(Q(4*(-1)**i, (2*i+1)*d**(2*i+1))
                 for d in (2, 3) for i in range(90))
    return series, series+Q(8, 181*2**181)


def root(x):
    scale = 10**40
    a = isqrt(x.numerator*scale**2//x.denominator)
    if a*a*x.denominator == x.numerator*scale**2:
        return (Q(a, scale),)*2
    return Q(a, scale), Q(a+1, scale)


def label(m, n, j, frequency):
    if n == 2 and j == 0:
        return 2
    if n == 2:
        base, term = 2*(1+m), 1-m+m*m
    else:
        base, term = 5*(1+m), 4-7*m+4*m*m
    u, v = root(term)
    lo, hi = (n*(n+1)+(2-m)*(2*x-1) for x in frequency)
    if n == 3 and m < 1:
        assert lo > 5+2*m+2*root(4-m+m*m)[1]
    if hi < base+2*u:
        return 1
    if lo > base+2*v:
        return 0
    assert lo == hi == base+2*u == base+2*v
    return 2


def certify(rows):
    poles = trig()
    frequencies = {(l, j): tuple((2*j*p/l)**2 for p in poles)
                   for l, count in RINGS.items() for j in range(count)}
    for l, count in RINGS.items():
        assert frequencies[l, count-1][0] > Q(1, 2)
    keys = [(l, n, j) for l, count in RINGS.items() for n in (2, 3) for j in range(count)]
    thresholds = {}
    for (l, n, j), row in zip(keys, rows, strict=True):
        assert row[:3] == (l, n, j)
        a, b = row[3:]
        f = frequencies[l, j]
        if a < 0:
            assert a == b == -1 and label(Q(1), n, j, f) != 1
        else:
            assert 0 < a <= b < 10**12 and b-a <= 2
            assert label(Q(a, 10**12), n, j, f) in (0, 2)
            assert label(Q(b, 10**12), n, j, f) in (1, 2)
        thresholds[l, n, j] = a, b
        if n == 3 and j and a >= 0:
            assert 0 < thresholds[l, 2, j][1] < a
    return frequencies


def angles(m):
    # phi increases from zero to pi. Each angle has two Gauss nodes per step.
    steps = 3072
    h = pi/steps
    offset = sqrt(3)/6
    r = m/(2-m)
    data = []
    period = 0.
    for i in range(steps):
        a = 1+r*cos(2*(i+.5-offset)*h)
        b = 1+r*cos(2*(i+.5+offset)*h)
        x, y = 2*h/sqrt(a), 2*h/sqrt(b)
        data.append((a, b, x, y))
        period += (x+y)/2
    return period, data


def magnus(n, frequency, angles):
    # Exponentiate the fourth-order traceless Magnus step directly.
    c, d = .5-frequency, n*(n+1)/4
    a, b, u, v = 1., 0., 0., 1.
    coeff = sqrt(3)/12
    for left, right, x, y in angles:
        p, q = (c-d*left)*x, (c-d*right)*y
        diag = coeff*(y*p-x*q)
        f, g = (x+y)/2, (p+q)/2
        z = diag*diag+f*g
        r = sqrt(abs(z))
        if r == 0:
            I, S = 1., 1.
        elif z < 0:
            I, S = cos(r), sin(r)/r
        else:
            I, S = cosh(r), sinh(r)/r
        l, t, w, h = I+S*diag, S*f, S*g, I-S*diag
        a, b, u, v = l*a+t*u, l*b+t*v, w*a+h*u, w*b+h*v
    return a+v, a*v-b*u, max(abs(u), abs(b))


def verify(details):
    tests = read("tests.csv", "L m100 n j kind period trace determinant", 560)
    thresholds = read("controls.csv", "L n j lower upper", 80)
    freq = certify(thresholds)
    values = {m: angles(m/100) for m in (5, 10, 20, 50, 75, 80, 95)}
    keys = [(l, m, n, j) for l, count in RINGS.items() for m in values
            for n in (2, 3) for j in range(count)]
    maxima = [0.]*3
    ambiguous = []
    counts = [0]*3
    for key, row in zip(keys, tests, strict=True):
        l, m, n, j = key
        kind = label(Q(m, 100), n, j, freq[l, j])
        assert row[:5] == (*key, kind)
        counts[kind] += 1
        period, data = values[m]
        t, d, off = magnus(n, float(freq[l, j][0]), data)
        for i, x in enumerate((period, t, d)):
            maxima[i] = max(maxima[i], abs(x-row[5+i]*1e-9))
        assert abs(d-1) < 2e-7
        if kind == 2:
            assert abs(abs(t)-2) < 2e-7 and off > 1e-6
        elif abs(abs(t)-2) < 2e-7:
            ambiguous.append(key)
        else:
            assert (abs(t) > 2) == (kind == 1)
    if details:
        print("nearest ambiguities", ambiguous)
        print("smallest exponential excess", min((abs(row[6])*1e-9-2, row[:4])
                                                  for row in tests if row[4] == 1))
        print("closest bounded approach", min((2-abs(row[6])*1e-9, row[:4])
                                                for row in tests if row[4] == 0))
    print("classification counts", counts, "numerically ambiguous", len(ambiguous))
    print("largest period, trace, determinant changes", maxima)
    assert max(maxima) < 2e-7
    print("596 verified", len(tests), len(thresholds))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
