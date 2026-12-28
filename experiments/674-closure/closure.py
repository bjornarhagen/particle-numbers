"""Multiply Fourier sums, propagate each mode, and measure phase increments."""

import cmath
import csv
from functools import cache
from itertools import product
from math import pi, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
C = sqrt(8/5)
N = 2048


@cache
def basis(k):
    return [cmath.exp(1j*k*j*tau/N) for j in range(N)]


def measure(a):
    points = [0j]*N
    for k, v in a.items():
        for j, z in enumerate(basis(k)):
            points[j] += v*z
    least = min(map(abs, points))
    assert least > tau/N * sum(abs(k*v) for k, v in a.items())
    total = sum(cmath.phase(x*y.conjugate()) for x, y in zip(points, points[-1:]+points[:-1]))
    assert abs(total/tau-round(total/tau)) < 1e-10
    return round(total/tau), least


def evolve(a, b, t, power=2):
    h = {}
    for j, x in a.items():
        for k, y in b.items():
            h[j+k] = h.get(j+k, 0)+x*y
    return {j: v*cmath.exp(-1j*t*j**power) for j, v in h.items()}


def fields(n, m, s, c=C):
    d = cmath.exp(-1j*s)
    return prepare(n, m, {0: c, -1: .5*d, 1: 1.5*d})


def prepare(n, m, profile, multi=False):
    a = {n+k: v*cmath.exp(1j*(.23+.37*(n+k))) for k, v in profile.items()}
    b = {m: cmath.exp(-.61j)}
    if multi:
        b[m+2] = .4*b[m]
    return a, b


def run():
    least = 1e6
    with (ROOT/"tests.csv").open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow("n m phase radius jitter tick initial partner result".split())
        for n, m, p, r, j, k in product((-2, 0, 3), (-1, 0, 2), (-1, 1),
                                        (-1, 0, 1), (-1, 0, 1), range(5)):
            a, b = fields(n, m, p*pi/8, C+r/40)
            u, x = measure(a)
            v, y = measure(b)
            w, z = measure(evolve(a, b, k*pi/4+j/32))
            least = min(least, x, y, z)
            assert (u, v) == (n+1, m)
            assert w == n+m+int((p+2*k) % 8 in (1, 7))
            out.writerow([n, m, p, r, j, k, u, v, w])
    print("674 minimum modulus", least)
    assert least > .1

    with (ROOT/"controls.csv").open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow("kind index n m wait initial partner result".split())
        for kind, indices, times in [(0, (0, 1), range(25)), (1, (-1, 1), range(1, 24)),
                                     (2, (0, 1), (0, 24))]:
            for i, n, m, k in product(indices, (-1, 2), (0, 1), times):
                t = k*pi/24
                if kind == 0:
                    a, b = prepare(n, m, {0: 1, 3: .8} if i else {0: 1})
                elif kind == 1:
                    a, b = fields(n, m, -t/2+i*pi/4)
                else:
                    a, b = prepare(n, m, {0: 1, 4: .6, -3: .2}, True)
                    if i:
                        a = {-j: v.conjugate() for j, v in a.items()}
                u, v, w = [measure(f)[0] for f in (a, b, evolve(a, b, t))]
                assert (w != u+v) == (kind == 1)
                if kind == 1:
                    assert measure(evolve({u: 1}, b, t))[0] == u+v
                out.writerow([kind, i, n, m, k, u, v, w])

    a, b = fields(0, 1, pi/8)
    other, _ = fields(0, 1, -pi/8)
    assert all(abs(abs(a[k])-abs(other[k])) < 1e-12 for k in a)
    for j in range(64):
        x = tau*j/64
        def mag(f, sign):
            return abs(sum(v*cmath.exp(1j*k*(sign*x-.37)) for k, v in f.items()))
        assert abs(mag(a, 1)-mag(other, -1)) < 1e-12
    assert [measure(evolve(f, b, pi/4, 1))[0] for f in (a, other)] == [2, 2]
    # Point on the ellipse that cancels the center at s+t = pi/4.
    z = complex(-1, -2)/sqrt(5)
    assert abs(C+cmath.exp(-1j*pi/4)*(1.5*z+.5/z)) < 1e-14


if __name__ == "__main__":
    run()
