"""Independent square scan, polynomial division, extrapolated mechanical flow."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, groupby, product
from math import ceil, isqrt, pi, prod, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name, header):
    with (ROOT/name).open(newline="") as stream:
        lines = csv.reader(stream)
        assert next(lines) == header.split()
        rows = [tuple(map(int, row)) for row in lines]
    assert all(len(row) == len(header.split()) for row in rows)
    return rows


def search():
    answers = {}
    squares = {i*i: i for i in range(1, 501)}
    # Odd C is necessary. Enumerate both parity starts without using
    # the driver's choice of a representative from each run.
    for c in range(5, 250001, 2):
        small = [a for a in range(1, isqrt((c-1)//2)+1) if c-a*a in squares]
        for length in range(1, min(9, len(small))+1):
            if 2*length in answers:
                continue
            for x in combinations(small, length):
                m = list(x)+[squares[c-t*t] for t in reversed(x)]
                if all((a+b) % 2 for a, b in zip(m, m[1:])):
                    answers[2*length] = c, m
                    break
    return answers


def polynomial(roots):
    p = [Q(1)]
    for x in roots:
        p = [a-x*b for a, b in zip([0]+p, p+[0], strict=True)]
    return p


def inverse(c, m):
    nodes = [Q(2*c-4*i*i, c) for i in m]
    first = polynomial(nodes)
    second = [Q(0)]*len(nodes)
    for j, x in enumerate(nodes):
        others = [v for v in nodes if v != x]
        scale = (-1)**j/prod(x-y for y in others)
        for i, v in enumerate(polynomial(others)):
            second[i] += v*scale
    second = [v/second[-1] for v in second]
    edges = []
    while len(second) > 1:
        remainder = [a-b for a, b in zip([0]+second, first, strict=True)]
        assert remainder[-2:] == [0, 0] and remainder[-3] > 0
        beta = remainder[-3]
        edges.append(beta/4)
        first, second = second, [x/beta for x in remainder[:-2]]
    assert first == [0, 1] and second == [1] and edges == edges[::-1]
    return edges[::-1]


def verify_designs(tests, details):
    choices = search()
    chains = {}
    for (n, group), label in zip(groupby(tests, key=lambda row: row[0]), range(2, 19, 2),
                                 strict=True):
        assert n == label
        block = list(group)
        if n not in choices:
            assert block == [(n, 0, 0, 0, 0, 0, 0)]
            continue
        c, m = choices[n]
        values = inverse(c, m)
        assert all(0 < x < 1 for x in values)
        assert m == sorted(set(m)) and all(a*a+b*b == c for a, b in zip(m, reversed(m)))
        for j, (row, a, v) in enumerate(zip(block, m, values+[Q(0)], strict=True)):
            assert row == (n, c, (-1)**(a+j), j+1, a, v.numerator, v.denominator)
        chains[n] = c, (-1)**m[0], values
        if details:
            print(n, c, m, "time", pi*sqrt(c)/2, "edges", [sqrt(float(v)) for v in values])
    print("first lengths", [chains[n][0] for n in (2, 4, 6, 8)])
    return chains


SUBDIVISIONS = range(1, 5)
WEIGHTS = tuple(float(prod(Q(i*i, i*i-j*j) for j in SUBDIVISIONS if j != i))
                for i in SUBDIVISIONS)


def transfer(chain, n, size, ppm):
    c, sign, squared = chain
    amp = size*1e-6
    edge = [sqrt(float(x))*(1-ppm*1e-6) for x in squared]
    edge.append(0.)
    horizon = pi*.5*sqrt(c)
    steps = ceil(32*horizon)

    def kick(x):
        # Expand the acceleration about 1 in powers of the displacement scale.
        out = []
        for j, v in enumerate(x):
            l, r = x[j-1], x[(j+1) % n]
            linear = -v+edge[j-1]*l+edge[j]*r
            quadratic = -v*v+edge[j-1]*l*l+edge[j]*r*r
            out.append(2*linear+amp*(quadratic+2*v*linear)+amp*amp*v*quadratic)
        return out

    x, v = [1.]+[0.]*(n-1), [0.]*n
    for _ in range(steps):
        endx, endv = x.copy(), v.copy()
        for i, weight in enumerate(WEIGHTS, 1):
            dt = horizon/(steps*i)
            a, b = x.copy(), v.copy()
            for _ in range(i):
                a = [a[j]+dt*b[j]/2 for j in range(n)]
                g = kick(a)
                b = [b[j]+dt*g[j] for j in range(n)]
                a = [a[j]+dt*b[j]/2 for j in range(n)]
            for j in range(n):
                endx[j] += weight*(a[j]-x[j])
                endv[j] += weight*(b[j]-v[j])
        x, v = endx, endv
    u = [2*z+amp*z*z for z in x]
    start = (1+amp/2)**2
    end = sum(.5*p*p+.25*w*w for p, w in zip(v, u, strict=True))
    end -= sum(.5*u[j]*u[j-1]*edge[j-1] for j in range(n))
    error = max(max(abs(a), abs(b-sign*(j+1 == n)))
                for j, (a, b) in enumerate(zip(v, x, strict=True)))
    return error, x[-1], v[-1], abs(end/start-1)


def verify(details):
    tests = read("tests.csv", "n C sign j m num den")
    controls = read("controls.csv", "n amp6 ppm error end velocity drift")
    chains = verify_designs(tests, details)
    settings = [(0, 0), (0, 100), (10, 0), (100, 0), (1000, 0), (10000, 0)]
    peaks = [0.]*4
    delta = [0.]*4
    for row, (n, (a, ppm)) in zip(controls, product((2, 4, 6, 8), settings), strict=True):
        assert row[:3] == (n, a, ppm)
        alt = transfer(chains[n], n, a, ppm)
        for j, value in enumerate(alt):
            peaks[j] = max(peaks[j], abs(value))
            delta[j] = max(delta[j], abs(value-row[j+3]*1e-10))
    print("largest absolute readings", peaks, "discrepancies", delta)
    assert max(delta) <= 1e-6
    print("planned predictions", max(r[3] for r in controls if r[1:3] == (0, 0)) < 10000,
          min(r[3] for r in controls if r[2]) > 100000,
          max(r[3] for r in controls if r[1]) > 10000000)
    print("602 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
