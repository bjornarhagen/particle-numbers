"""Reciprocal deficit couplings, all active from launch."""

import csv
from itertools import product
from math import ceil, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
T = pi*sqrt(11)/2
STAR = 6*pi/(5/sqrt(11)+sqrt(2))


def run(signs, amplitude, load):
    a, ell = amplitude/1000, load/1000
    k = 3/22

    def fields(x):
        u = [-z*(2+a*z) for z in x]
        r, s, t, d = u
        return u, [r-k*(s+t)-ell*d, s-k*(r+t), t-k*(r+s), d-ell*r]

    def energy(x, v):
        u, g = fields(x)
        return sum(p*p/2+z*w/4 for p, z, w in zip(v, u, g))

    def rhs(z):
        x = z[:4]
        _, g = fields(x)
        return z[4:]+[(1+a*b)*w for b, w in zip(x, g)]

    y = list(signs)+[0.]*5
    start = energy(y[:4], y[4:])
    last = 0.
    for target in ([T, STAR] if load else [T, 2*T, 3*T, 4*T]):
        steps = ceil(256*(target-last))
        h = (target-last)/steps
        for _ in range(steps):
            f = rhs(y)
            g = rhs([b+h*w/2 for b, w in zip(y, f)])
            r = rhs([b+h*w/2 for b, w in zip(y, g)])
            s = rhs([b+h*w for b, w in zip(y, r)])
            y = [b+h*(p+2*(q+u)+v)/6 for b, p, q, u, v in zip(y, f, g, r, s)]
        drift = abs(energy(y[:4], y[4:])/start-1)
        out = y[:4]+[y[7]] if load else y[:3]+y[4:7]
        yield [round(1e10*z) for z in out+[drift]]
        last = target


def make(name, header, loads):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for signs in product((-1, 1), repeat=3):
            for a, ell in product((0, 1, 10, 50, 100, 250), loads):
                key = list(signs)+[a]+([ell] if ell else [])
                for j, values in enumerate(run(signs, a, ell), start=1):
                    writer.writerow(key+[j]+values)


if __name__ == "__main__":
    make("tests.csv", "s1 s2 s3 a1000 j x1 x2 x3 v1 v2 v3 drift", (0,))
    make("controls.csv", "s1 s2 s3 a1000 l1000 j x1 x2 x3 D velocity drift", (1, 10, 100))
