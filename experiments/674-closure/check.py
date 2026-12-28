"""Read the translated analytic shapes and count oriented real-axis crossings."""

import argparse
import csv
from cmath import exp
from functools import lru_cache
from itertools import product
from math import cos, pi, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(file, header):
    with (ROOT/file).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        for r in data:
            yield tuple(map(int, r))


@lru_cache(None)
def points(k, count):
    return [exp(1j*k*tau*(j+.31)/count) for j in range(count)]


def winding(poly, rate):
    radius = min(abs(v) for v in poly)
    assert radius > rate*tau/len(poly)
    result = 0
    prev = poly[-1]
    for v in poly:
        orient = prev.real*v.imag-v.real*prev.imag
        if prev.imag <= 0 < v.imag and orient > 0:
            result += 1
        if prev.imag > 0 >= v.imag and orient < 0:
            result -= 1
        prev = v
    return result, radius


@lru_cache(None)
def ellipse(k, shift, c):
    # Spatial translation and a common complex phase cannot change winding.
    z = points(1, 3079)
    rot = exp(-1j*shift)
    field = [a*(c+rot*complex(2*b.real, b.imag)) for a, b in zip(points(k, len(z)), z)]
    return winding(field, abs(k)*(c+2)+2)


@lru_cache(None)
def simple(kind, index, n, m, time):
    count = 977
    if kind == 0:
        # Two phases can be absorbed into a spatial shift and one rotation.
        a = [u*(1+.8*index*v) for u, v in zip(points(n+m, count), points(3, count))]
        return winding(a, abs(n+m)*1.8+2.4)[0]
    assert time in (0, 24)
    # At either read the entire field is just a translate of the product.
    values = []
    for z in points(1, count):
        x = z*exp(.37j)
        a = x**n*(1+.6*x**4+.2*x**-3)
        b = z**m*(1+.4*z**2) if m is not None else 1
        values.append((a.conjugate() if index else a)*b)
    return winding(values, 16)[0]


def check(details):
    c = sqrt(1.6)
    data = rows("tests.csv", "n m phase radius jitter tick initial partner result")
    keys = product((-2, 0, 3), (-1, 0, 2), (-1, 1), range(-1, 2), range(-1, 2), range(5))
    minimum = 1.
    for key, row in zip(keys, data, strict=True):
        n, m, p, r, j, k = key
        angle = p*pi/8
        obs = angle+k*pi/4+j/32
        u, h = ellipse(n, angle, c+.025*r)
        w, g = ellipse(n+m, obs, c+.025*r)
        assert (c+.025*r)**2*(cos(obs)**2/4+sin(obs)**2) != 1
        assert w-n-m == int((c+.025*r)**2*(cos(obs)**2/4+sin(obs)**2) < 1)
        assert row == key+(u, m, w) and u == n+1
        minimum = min(minimum, h, g)
    assert minimum > .1

    tab = rows("controls.csv", "kind index n m wait initial partner result")
    for kind in range(3):
        indices = (-1, 1) if kind == 1 else (0, 1)
        times = (range(25), range(1, 24), (0, 24))[kind]
        for index, n, m, wait in product(indices, (-1, 2), (0, 1), times):
            if kind == 1:
                s = index*pi/4
                half = wait*pi/48
                before = ellipse(n, s-half, c)[0]
                after = ellipse(n+m, s+half, c)[0]
                assert after == 2*n+m+1-before
                assert simple(0, 0, before, m, wait) != after
            else:
                before = simple(kind, index, n, None if kind == 2 else 0, 0)
                after = simple(kind, index, n, m, wait)
                assert after == before+m
            assert next(tab) == (kind, index, n, m, wait, before, m, after)
    assert next(tab, None) is None
    assert abs(c*c*(.5/4+.5)-1) < 1e-14
    assert ellipse(1, pi/8, c)[0] == ellipse(1, -pi/8, c)[0] == 2
    if details:
        print("Independent main minimum", minimum)
    print("674 verified 810 readings, 400 controls and the wrong phase law")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
