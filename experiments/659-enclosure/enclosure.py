"""Outward endpoint arithmetic and a whole-step Taylor remainder box."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = 2**112
OUTPUT = 10**7
ORDER = 16
ZERO = (0, 0)
ONE = (BASE, BASE)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def scale(a, n):
    if n < 0:
        return n*a[1], n*a[0]
    return n*a[0], n*a[1]


def divide(a, n):
    assert n > 0
    return a[0]//n, -((-a[1])//n)


def multiply(a, b):
    products = a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]
    return divide((min(products), max(products)), BASE)


def convolution(a, b, n):
    lower = upper = 0
    for i in range(n+1):
        x, y = a[i]
        u, v = b[n-i]
        products = x*u, y*u, x*v, y*v
        lower += min(products)
        upper += max(products)
    return divide((lower, upper), BASE)


def rational(x):
    return divide(scale(ONE, x.numerator), x.denominator)


def atan_inverse(k):
    # Bracket by partial sums ending in a negative and a positive term.
    lo = sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(32))
    hi = lo+F(1, 65*k**65)
    return rational(lo)[0], rational(hi)[1]


PI = add(scale(atan_inverse(5), 16), scale(atan_inverse(239), -4))
ROOT_LO = isqrt(2*BASE**2)
OMEGA = ROOT_LO, ROOT_LO+1
T = divide(multiply(PI, OMEGA), 2)


def jets(state, order):
    # Coefficients of t^k (derivatives divided by k!).
    series = [[interval] for interval in state]
    x, p = series[:2]
    force, source = [], []
    if len(state) == 5:
        intensity, slope, speed = series[2:]
    for k in range(order):
        square = convolution(x, x, k)
        displacement = add(scale(x[k], 2), square)
        potential = scale(displacement, -1)
        if len(state) == 5:
            potential = add(potential, scale(intensity[k], -2))
            g = add(scale(displacement, -2), scale(intensity[k], -16))
            source.append(add(g, scale(ONE, -1)) if k == 0 else g)
            intensity.append(divide(slope[k], k+1))
            a = add(speed[k], convolution(source, intensity, k))
            slope.append(divide(scale(a, 2), k+1))
            speed.append(divide(convolution(source, slope, k), k+1))
        force.append(potential)
        x.append(divide(p[k], k+1))
        p.append(divide(add(potential, convolution(force, x, k)), k+1))
    return series


@lru_cache(maxsize=None)
def remainder(size):
    # The box proof in README.md applies to both free and coupled steps.
    widths = (BASE//4, BASE//4, BASE//4, BASE//2, BASE)
    box = tuple((-r, r) for r in widths[:size])
    return [poly[-1] for poly in jets(box, ORDER+1)]


def step(state, dt):
    assert 0 < dt[0] <= dt[1] and 24*dt[1] <= BASE
    bounds = (BASE//8, BASE//8, BASE//5, BASE//4, 3*BASE//4)
    for (lower, upper), r in zip(state, bounds[:len(state)], strict=True):
        assert -r <= lower <= upper <= r
    end = []
    for poly, tail in zip(jets(state, ORDER), remainder(len(state)), strict=True):
        value = tail
        for coefficient in reversed(poly):
            value = add(multiply(value, dt), coefficient)
        end.append(value)
    return tuple(end)


def propagate(state, duration, steps):
    dt = divide(duration, steps)
    for _ in range(steps):
        state = step(state, dt)
    return state


def pulse(state, level, j):
    intensity = F(level, 10000)
    speed = intensity*(1+16*intensity)
    coupled = (*state, rational(intensity), ZERO, rational(speed))
    return propagate(coupled, rational(F(j, 64)), 4*j)[:2]


@lru_cache(maxsize=None)
def prepare(level, j):
    state = pulse((ZERO, ZERO), level, j)
    return propagate(state, add(T, rational(F(-j, 64))), 64)


def observe(y, d, j):
    initial = prepare(y-100*d, j)
    release = pulse(initial, y, j)
    later = propagate(release, divide(T, 2), 32)
    return (divide(scale(release[1], -3200), j),
            divide(scale(multiply(later[0], OMEGA), -3200), j))


def enclose(z):
    lo, hi = z
    assert lo <= hi
    nearest = ((lo+hi)*OUTPUT+BASE)//(2*BASE)
    assert (2*nearest-1)*BASE < 2*OUTPUT*lo <= 2*OUTPUT*hi < (2*nearest+1)*BASE
    return nearest-1, nearest+1


def write(j, name, limits):
    rows = []
    widths, errors = [0, 0], [0, 0]
    for y in range(431, 1132, 100):
        for d in range(-3, 4):
            row = [j, y, d]
            for i, pair in enumerate(observe(y, d, j)):
                ends = enclose(pair)
                widths[i] = max(widths[i], pair[1]-pair[0])
                errors[i] = max(errors[i], *(abs(z-OUTPUT*d) for z in ends))
                assert 1000*errors[i] <= OUTPUT*limits[i]
                row.extend(ends)
            rows.append(row)
    print("659", j, "width numerators", widths, "over", BASE, "bounds x1e7", errors, flush=True)
    assert len(rows) == 56
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("j y d Dlo Dhi Wlo Whi".split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This proof requires assertions")
    write(1, "tests.csv", (1, 2))
    write(8, "controls.csv", (42, 40))
