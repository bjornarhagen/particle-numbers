"""Independent factorial series, feedback estimates and quadratic inequalities."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
TICK = 10**15


def read(file, names):
    with (HERE/file).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == names.split()
        return [tuple(map(int, row)) for row in table]


def norm(j):
    return 2*prod(Q(i-1, i) for i in range(2, 8*j+1, 2))


def feedback(h, t):
    mass, square, cube = [h*norm(j) for j in (1, 2, 3)]
    unit = mass*square
    worst = Q(1, 10)
    assert Q("1.05")*(Q(".2")**2+Q(".225")**2) < worst
    cap = unit*worst
    assert cap < Q(".001")
    speed = Q(".42")*h
    u = speed*t
    pulse_cubed = cube+3*square*u+3*mass*u*u+t*u**3
    assert mass+16*Q(".225")**2*pulse_cubed+(
        Q("1.05")*(Q("1.001")**2-1)*mass*(1+u)) < 2*speed
    cross = 2*speed*Q(89, 4)*h*mass
    tail = speed**2*t**3/3
    restoring = (3+cap)*cap**2*t*t
    incoming = (1+cap)*(square+cross+tail)*mass*worst
    assert incoming+restoring < 2*cap
    return unit, (incoming-cap+restoring+cap**2)/worst


def kernel(h, t, j):
    # Permit source time and distance to vary independently.
    base = 4 if j == 0 else 20
    x = 12 if j == 0 else 6
    dts = [t+h*(a*Q(1, 2)-base+b*Q(9, 4)) for a, b in product((-1, 1), repeat=2)]
    dxs = [h*(x+i) for i in (-2, 2)]
    assert min(dts) >= max(dxs)
    args = [(dt**2-dx**2)/2 for dt, dx in product(dts, dxs)]
    assert min(args) >= 0 and max(args) <= 5
    c = (max(args)+min(args))/2
    radius = max(args)-c
    value = sum((-c)**k/factorial(k)**2 for k in range(19))
    derivative = -sum((-c)**k/(factorial(k)*factorial(k+1)) for k in range(18))
    eps = Q(1, 10**18)
    assert Q(5**19, factorial(19)**2) < eps
    assert Q(5**18, factorial(18)*factorial(19)) < eps
    edges = [value+shift*(derivative+ds)+dv
             for shift, ds, dv in product((-radius, radius), (-eps, eps), (-eps, eps))]
    return min(edges)-radius**2/4, max(edges)+radius**2/4


@lru_cache(None)
def coefficients(m, t, pct, orientation):
    h = Q(1, m)
    area, cost = feedback(h, t+h/2)
    gains = (1-Q(pct, 100), 1+Q(pct, 100))
    out = []
    for j, direction in enumerate((-orientation, orientation)):
        all_terms = [direction*area*gain*k
                     for k, gain in product(kernel(h, t, j), gains)]
        out.append(TICK*(min(all_terms)-max(gains)*cost))
    return out


def nonnegative(a, b, c):
    # A = .1+.1s, 0 <= s <= 1. Test the polynomial against zero.
    if min(c, a+b+c) < 0:
        return False
    if b < 0 < 2*a+b:
        return 4*a*c >= b*b
    return True


def check_margin(m, t, pct, orientation, sign, saved):
    x, y = coefficients(m, t, pct, orientation)
    first, second = Q(1, 10), Q(4+sign, 40)
    a = (x+y)/100
    b = 2*first*(first*x+second*y)
    c = first**2*x+second**2*y
    assert nonnegative(a, b, c-saved)
    assert not nonnegative(a, b, c-saved-1)


def check(details):
    tests = read("tests.csv", "m p sign early15 reversed15 pass")
    controls = read("controls.csv", "i sign lo15 hi15")
    choices = sorted([96+8*i for i in range(9)]+[192, 224, 256, 384, 512])
    for row, key in zip(tests, product(choices, (0, 1, 5), (-1, 1)), strict=True):
        m, pct, sign, early, reverse, passed = row
        assert row[:3] == key
        check_margin(m, Q(63, 2*m), pct, sign, sign, early)
        check_margin(m, Q(14, 5), pct, -sign, sign, reverse)
        assert passed == (early > 10**7 and reverse > 10**7)
    state = {}
    for row, key in zip(controls, product(range(140, 301), (-1, 1)), strict=True):
        i, sign, low, high = row
        assert row[:2] == key
        check_margin(128, Q(i, 100), 1, 1, sign, low)
        check_margin(128, Q(i, 100), 1, -1, sign, -high)
        state[i, sign] = 1 if low > 0 else -1 if high < 0 else 0
    if details:
        print("primary", [r for r in tests if r[:2] == (128, 1)])
        print("intermediate", [r for r in controls if r[0] == 180])
        for pct in (0, 1, 5):
            passed = [m for m in choices if all(r[-1] for r in tests if r[:2] == (m, pct))]
            print("pct, certified m", pct, passed)
        previous = None
        for i in range(140, 301):
            pair = state[i, -1], state[i, 1]
            if pair != previous:
                print("from", i, "signs", pair)
                previous = pair
    print("634 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
