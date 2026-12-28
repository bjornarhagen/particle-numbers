"""Independent quadratic system, integer balls and scalar Taylor majorant."""

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 10**38
PLACES = 10**7
DEGREE = 19
EMPTY = (0, 0)
ONE = (UNIT, 0)


def quotient(c, r, d):
    # Ball (c +/- r) divided by positive d, still in units of 1/UNIT.
    center, residual = divmod(c, d)
    return center, (r+residual+d-1)//d


def linear(*terms):
    c = r = 0
    for factor, (x, a) in terms:
        c += factor*x
        r += abs(factor)*a
    return c, r


def times(a, b):
    x, r = a
    y, s = b
    return quotient(x*y, abs(x)*s+abs(y)*r+r*s, UNIT)


def coefficient(a, b, degree):
    c = r = 0
    for i in range(degree+1):
        x, p = a[i]
        y, q = b[degree-i]
        c += x*y
        r += (abs(x)+p)*q+abs(y)*p
    return quotient(c, r, UNIT)


def root(n, d):
    # Bisection of the integer lattice, no floating operations.
    target = n*UNIT*UNIT
    a, b = 0, UNIT
    while b*b*d <= target:
        b *= 2
    while b-a > 1:
        mid = (a+b)//2
        if mid*mid*d <= target:
            a = mid
        else:
            b = mid
    assert a*a*d <= target < b*b*d
    return a, 1


def half_period():
    # 6 asin(1/2), with a geometric bound for all omitted coefficients.
    length = 75
    partial = sum(Fraction(6*comb(2*k, k), (2*k+1)*4**k*2**(2*k+1))
                  for k in range(length))
    tail = Fraction(8, 2**(2*length+1))
    assert tail*UNIT < 1
    pi = int(partial*UNIT), 2
    return times(pi, root(1, 2))


HALF = half_period()
WRITE_FACTOR = root(5000, 1)
TAIL = (2*UNIT+12**(DEGREE+1)-1)//12**(DEGREE+1)


def series(state):
    # x=C, p=C', u=(C²-1)/2, complex field (a,b), derivative (r,s), intensity z.
    coupled = len(state) == 8
    coeffs = [[ball] for ball in state]
    x, p, u = coeffs[:3]
    total, force = [], []
    if coupled:
        a, b, r, s, z = coeffs[3:]
    for n in range(DEGREE):
        if coupled:
            total.append(linear((1, u[n]), (1, z[n])))
            force.append(linear((-int(n == 0), ONE), (-4, u[n]), (-16, z[n])))
            a.append(quotient(*r[n], n+1))
            b.append(quotient(*s[n], n+1))
            r.append(quotient(*coefficient(force, a, n), n+1))
            s.append(quotient(*coefficient(force, b, n), n+1))
            square_derivative = linear((2, coefficient(a, r, n)), (2, coefficient(b, s, n)))
            z.append(quotient(*square_derivative, n+1))
        else:
            total.append(u[n])
        acceleration = linear((-2, coefficient(x, total, n)))
        x.append(quotient(*p[n], n+1))
        p.append(quotient(*acceleration, n+1))
        u.append(quotient(*coefficient(x, p, n), n+1))
    return coeffs


def advance(state, duration, count):
    step = quotient(*duration, count)
    # A=21 or 2 bounds the coefficient 1-norm of each RHS polynomial.
    # On a box of radius two the kth Taylor coefficient is <=2*(2A)^k.
    cap = 21 if len(state) == 8 else 2
    assert step[0] > step[1] and 24*cap*(step[0]+step[1]) <= UNIT
    for _ in range(count):
        assert all(2*(abs(x)+r) <= 3*UNIT for x, r in state)
        final = []
        for poly in series(state):
            value = poly[-1]
            for term in reversed(poly[:-1]):
                x, r = times(step, value)
                value = x+term[0], r+term[1]
            final.append((value[0], value[1]+TAIL))
        state = tuple(final)
    return state


def contact(triple, intensity, j):
    i = intensity
    state = (*triple, root(i, 10000), EMPTY, EMPTY, root(i*(10000+16*i), 10000**2),
             quotient(i*UNIT, 0, 10000))
    return advance(state, quotient(j*UNIT, 0, 64), 8*j)[:3]


@lru_cache(maxsize=None)
def history(j, x):
    left = contact((ONE, EMPTY, EMPTY), x, j)
    gap = linear((1, HALF), (-1, quotient(j*UNIT, 0, 64)))
    return advance(left, gap, 128)


def solve(j, y, d):
    released = contact(history(j, y-100*d), y, j)
    written = advance(released, quotient(*HALF, 2), 64)
    read = linear((-50, released[1]))
    write = times(WRITE_FACTOR, linear((1, ONE), (-1, written[0])))
    return tuple(linear((64//j, ball)) for ball in (read, write))


def certify(j, name, details):
    worst = [0, 0]
    max_radius = [0, 0]
    budgets = {1: (10000, 20000), 8: (420000, 400000)}[j]
    with (ROOT/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "j y d Dlo Dhi Wlo Whi".split()
        cases = product([431, 531, 631, 731, 831, 931, 1031, 1131], range(-3, 4))
        for (y, d), row in zip(cases, table, strict=True):
            values = tuple(map(int, row))
            assert len(values) == 7 and values[:3] == (j, y, d)
            for i, (x, r) in enumerate(solve(j, y, d)):
                lower, upper = values[3+2*i:5+2*i]
                # Require even the tighter common rounding cell to contain the replay ball.
                assert upper == lower+2 and r >= 0
                assert 2*PLACES*(abs(x-(lower+1)*(UNIT//PLACES))+r) < UNIT
                error = max(d*PLACES-lower, upper-d*PLACES)
                assert error <= budgets[i], (j, y, d, i, error)
                worst[i] = max(worst[i], error)
                max_radius[i] = max(max_radius[i], r)
    if details:
        print(name, "budget used x1e7", worst, "maximum radius x1e38", max_radius, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This proof requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    certify(1, "tests.csv", details)
    certify(8, "controls.csv", details)
    print("659 certified 56 inputs at each of two contact widths")
