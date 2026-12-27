"""Audit study 386 on a polynomial grid and via the transformed phase integral."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRID = 10**12


def algebra():
    # No divisions by the formal W, F or P at the interpolation nodes.
    values = range(1, 11)
    for x, b, u in product(values, repeat=3):
        B = b+1
        D = 1-u
        rho = 1-x
        p = (x+b)*(u*(1+x)-2*x*x)
        assert p == -2*x**3+(u-2*b)*x*x+u*B*x+u*b
        dp = u*B+2*(u-2*b)*x-6*x*x
        w = (4-u)*B-2*B**2-2*D+2*(B-rho)*(B-D*(2-rho))
        assert w == u*B*(1+2*x)-2*D*x**2
        dw = 2*u*B-4*D*x
        wss = -4*D*p+(u*B-2*D*x)*dp
        s = B*(2+u)-2*D
        j = wss-(6*rho-2*B-4*D)*w-8*D*(B-rho)*x**2
        assert j == s*(2*x*x+u*(B-2))
        f = 2*s*x*x*(x+b)+3*s*u*x*(x+B)+3*(B*u)**2
        assert f == s*(2*x**3+(2*b+3*u)*x*x+3*B*u*x)+3*B*B*u*u
        df = s*(6*x*x+(4*b+6*u)*x+3*B*u)
        ddf = s*(12*x+4*b+6*u)
        delta = 3*s*u*(3*u*(B+2)-2*b*b)
        assert w*p*df*df+2*dw*f*df*p == (
            w*f*(2*p*ddf+dp*df)+4*j*f*f+delta*w**3)
    for q, b in product(values, repeat=2):
        a = F(q, q+1)
        u = 2*a*q
        D = (1-q)*(1+a)
        B = 1+b
        assert 1-D == u
        assert B**2*u-b*((2+u)*B-2*D) == 2*(a-b)*(q+b)
        critical = 2*D/(2+u)
        assert critical == F((1-q)*(1+2*q), 1+q+q*q)
        t = (critical-(1-q))/(a+q)
        assert t == F((1-q)**2*(1+q), (1+q+q*q)*(2+q))
        # Clear d in t/d to include the formal check q=1.
        assert t == F(q*(1-q), 1+q+q*q)*F(1-q*q, q*(2+q))
    # t_c has numerator 1-q+O(q²), denominator 2+3q+O(q²).
    assert F(-2-3, 2**2) == -F(5, 4)


@lru_cache(None)
def coefficients(length):
    return tuple(comb(2*i, i) for i in range(length))


def integral(alpha, beta, bits):
    assert 0 <= alpha <= beta <= F(2, 3)
    unit, length = 1 << bits, 2*bits
    denominator = 2*alpha.denominator*beta.denominator
    slope = (alpha+beta)*denominator
    offset = (beta-alpha)*denominator/2
    lag = alpha*beta*denominator
    assert all(x.denominator == 1 for x in (slope, offset, lag))
    slope, offset, lag = int(slope), int(offset), int(lag)
    lo = hi = low_sum = high_sum = unit
    old_lo = old_hi = 0
    moments = coefficients(length)
    for j in range(length-1):
        a, b = j*slope+offset, max(0, j-1)*lag
        divisor = denominator*(j+1)
        next_lo = (a*lo-b*old_hi)//divisor
        next_hi = -((b*old_lo-a*hi)//divisor)
        old_lo, old_hi = lo, hi
        lo, hi = max(0, next_lo), next_hi
        assert lo <= hi
        low_sum += (lo*moments[j+1]) >> (2*j+2)
        high_sum -= (-hi*moments[j+1]) >> (2*j+2)
    lower = F(low_sum, unit)
    upper = F(high_sum, unit)+3*F(2, 3)**length
    assert 0 <= upper-lower < F(1, 2**128)
    return lower, upper


def geometry(q):
    a = 1-q
    c = 1+q/(1+q)
    b = 2*a*c/(3-a*c)
    assert 0 < a < b < c
    return a/(c-a), (b-a)/(c-a)


def phase(q, n, bits):
    d, t = geometry(q)
    alpha, beta = t/(t+d), t*(1+d)/(t+d)
    lo, hi = integral(alpha, beta, bits)
    goal = 4*n*n/(d+1)
    if hi**2 < goal:
        return -1
    if lo**2 > goal:
        return 1
    raise ArithmeticError("uncertain phase")


def root(x, bits):
    scale = 1 << bits
    target = x*scale**2
    lo, hi = 0, scale
    while hi*hi <= target:
        hi *= 2
    while hi > lo+1:
        mid = (lo+hi)//2
        if mid*mid <= target:
            lo = mid
        else:
            hi = mid
    return F(lo, scale), F(lo if lo*lo == target else hi, scale)


def read(name, header, count):
    with (HERE/name).open("r", encoding="ascii", newline="") as handle:
        lines = csv.reader(handle)
        assert next(lines) == header.split()
        rows = [tuple(map(int, row)) for row in lines]
    assert len(rows) == count and all(len(row) == len(header.split()) for row in rows)
    return rows


def resolved(row, intervals):
    for a, b, (x, y) in zip(row[::2], row[1::2], intervals, strict=True):
        assert 0 < a <= b and x <= y
        if not (a <= GRID*x <= GRID*y < a+1 and b-1 < GRID*x <= GRID*y <= b):
            return False
    return True


def check_limits(row, bits):
    low, high = integral(F(0), F(1, 2), bits)
    c, d = low**2/2, high**2/2
    return resolved(row, [(low, high), (c, d), (5*c/4, 5*d/4), root(F(3), bits)])


def check_level(row, bits):
    n = row[0]
    lo, hi = F(row[1], GRID), F(row[2], GRID)
    assert 0 < lo < hi < 1
    if phase(lo, n, bits) != 1 or phase(hi, n, bits) != -1:
        return False
    factor = 4*n*n
    half = F(1, 2)
    for i in range(bits//2):
        q = (lo+hi)/2
        if phase(q, n, bits) < 0:
            hi = q
        else:
            lo = q
        if i % 12 != 11:
            continue
        small, left = geometry(hi)
        large, right = geometry(lo)
        k_min = integral(F(0), left, bits)[0]
        k_max = integral(F(0), right, bits)[1]
        length_min = root(k_min**2*(3*small+left+1)/factor, bits)[0]
        length_max = root(k_max**2*(3*large+right+1)/factor, bits)[1]
        if resolved(row[1:], [(lo, hi), (left, right), (factor*lo, factor*hi),
                              (factor*(half-right), factor*(half-left)),
                              (length_min, length_max)]):
            return True
    return False


def certify(row, test):
    for bits in (160, 224, 320, 512):
        try:
            if test(row, bits):
                return
        except ArithmeticError:
            continue
    raise ArithmeticError(("unresolved or wrong bounds", row))


def check_predictions(roots, levels, details):
    limits = [(F(a, GRID), F(b, GRID)) for a, b in zip(roots[::2], roots[1::2], strict=True)]
    failures = []
    if not F(696, 1000) < limits[1][0] <= limits[1][1] < F(697, 1000):
        failures.append("limit")
    for pos, name in enumerate(("q", "t", "scaled q", "scaled t", "length")):
        pairs = [(F(row[1+2*pos], GRID), F(row[2+2*pos], GRID)) for row in levels]
        if pos in (0, 1):
            assert all(0 < x <= y < F(1, pos+1) for x, y in pairs)
        if pos in (0, 1, 4):
            a, b = {0: (F(1, 6), F(1, 5)), 1: (F(28, 100), F(32, 100)),
                    4: (F(158, 100), F(160, 100))}[pos]
            if not a < pairs[0][0] <= pairs[0][1] < b:
                failures.append(("one turn", name))
        if pos >= 2:
            pairs.append(limits[pos-1])
            x, y = pairs[-2]
            a, b = pairs[-1]
            if max(abs(y-a), abs(b-x)) >= F(1, 1000):
                failures.append(("distance from limit", name))
        if pos in (0, 2):
            pairs.reverse()
        for (_, upper), (lower, _) in zip(pairs, pairs[1:]):
            if pos < 2:
                assert upper < lower
            elif upper >= lower:
                failures.append(("monotonicity", name, upper, lower))
    if details:
        print("limits", limits)
        for n, *fields in levels:
            print("turns", n, "lower and upper endpoints in trillionths", fields)
    return failures


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    algebra()
    tail = "scaled_q_lo12 scaled_q_hi12 scaled_t_lo12 scaled_t_hi12 length_lo12 length_hi12"
    roots, = read("roots.csv", "k_lo12 k_hi12 "+tail, 1)
    levels = read("levels.csv", "n q_lo12 q_hi12 t_lo12 t_hi12 "+tail, 16)
    certify(roots, check_limits)
    for n, row in enumerate(levels, 1):
        assert n == row[0]
        certify(row, check_level)
    failures = check_predictions(roots, levels, details)
    print("386 checked the polynomial identity, three scaled limits and 16 critical shapes.")
    print("misses", failures)


if __name__ == "__main__":
    main()
