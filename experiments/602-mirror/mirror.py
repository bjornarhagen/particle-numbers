"""Fixed wells, exact inverse spectral weights and numerical transfer challenges."""

import csv
from fractions import Fraction as Q
from math import ceil, isqrt, pi, prod, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CAP = 250000


def search():
    pairs = {}
    for a in range(1, isqrt(CAP//2)+1):
        for b in range(a+1, isqrt(CAP-a*a)+1, 2):
            pairs.setdefault(a*a+b*b, []).append((a, b))
    results = {}
    for c, options in sorted(pairs.items()):
        # One entry from each successive parity run, smallest always first.
        chosen = []
        for a, b in options:
            if chosen and (chosen[-1][0]-a) % 2 == 0:
                continue
            chosen.append((a, b))
            n = len(chosen)*2
            if n <= 18 and n not in results:
                m = [x for x, y in chosen]+[y for x, y in reversed(chosen)]
                results[n] = c, m
    return results


def couplings(c, m):
    # Monic orthogonal polynomials for the eigenvalues of 2K.
    nodes = [2-Q(4*j*j, c) for j in m]
    weights = [1/abs(prod(x-y for y in nodes if y != x)) for x in nodes]
    previous = [0]*len(m)
    current = [Q(1)]*len(m)
    norm = None
    values = []
    for i in range(len(m)):
        size = sum(w*f*f for w, f in zip(weights, current, strict=True))
        assert size > 0
        assert sum(w*f*f*x for w, f, x in zip(weights, current, nodes, strict=True)) == 0
        beta = size/norm if norm is not None else 0
        if i:
            values.append(beta/4)
        previous, current = current, [x*f-beta*g for x, f, g in zip(nodes, current,
                                                                   previous, strict=True)]
        norm = size
    assert not any(current) and values == values[::-1]
    assert previous == [previous[0]*(-1)**j for j in range(len(m))]
    return values


def simulate(weights, c, sign, amp, ppm):
    edges = [sqrt(float(v))*(1-ppm/1e6) for v in weights]
    n = len(edges)+1
    t = pi*sqrt(c)/2
    count = ceil(t*256)
    dt = t/count

    def deficits(x):
        w = [-(2+amp*y)*y for y in x]
        u = w.copy()
        for j, h in enumerate(edges):
            u[j] -= h*w[j+1]
            u[j+1] -= h*w[j]
        return w, u

    def force(x):
        _, u = deficits(x)
        return [(1+amp*y)*v for y, v in zip(x, u, strict=True)]

    def energy(x, v):
        w, u = deficits(x)
        return sum(.5*a*a+.25*b*z for a, b, z in zip(v, w, u, strict=True))

    x, v = [1.]+[0.]*(n-1), [0.]*n
    start = energy(x, v)
    for _ in range(count):
        a = force(x)
        u = [v[i]+dt*a[i]/2 for i in range(n)]
        b = force([x[i]+dt*v[i]/2 for i in range(n)])
        w = [v[i]+dt*b[i]/2 for i in range(n)]
        d = force([x[i]+dt*u[i]/2 for i in range(n)])
        z = [v[i]+dt*d[i] for i in range(n)]
        e = force([x[i]+dt*w[i] for i in range(n)])
        for i in range(n):
            x[i] += dt*(v[i]+2*u[i]+2*w[i]+z[i])/6
            v[i] += dt*(a[i]+2*b[i]+2*d[i]+e[i])/6
    error = max(map(abs, x[:-1]+[x[-1]-sign]+v))
    return error, x[-1], v[-1], abs(energy(x, v)/start-1)


def tables():
    tests, controls = [], []
    designs = search()
    for n in range(2, 19, 2):
        if n not in designs:
            tests.append((n, 0, 0, 0, 0, 0, 0))
            print(n, "no design within", CAP)
            continue
        c, m = designs[n]
        values = couplings(c, m)
        parity = (-1)**m[0]
        print(n, "C", c, "frequencies", m, "sign", parity,
              "largest denominator bits", max(x.denominator.bit_length() for x in values))
        for j, (a, x) in enumerate(zip(m, values+[Q(0)], strict=True), 1):
            tests.append((n, c, parity, j, a, x.numerator, x.denominator))
        if n <= 8:
            for size, ppm in ((0, 0), (0, 100), (10, 0), (100, 0), (1000, 0), (10000, 0)):
                trial = simulate(values, c, parity, size/1e6, ppm)
                controls.append((n, size, ppm, *(round(x*1e10) for x in trial)))
    return tests, controls


def save(name, columns, data):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    main, checks = tables()
    save("tests.csv", "n C sign j m num den", main)
    save("controls.csv", "n amp6 ppm error end velocity drift", checks)
