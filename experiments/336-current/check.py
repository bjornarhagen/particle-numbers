"""Independent sine-sum, spectral and binary likelihood checks."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 1 << 100
RATES = {2, 3, 4, 8, 16, 29, 32, 64, 128}


def read(file, header):
    with (BASE / file).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        return list(rows)


def stored(x, lo, hi):
    assert 2*x-1 <= 2*10**6*lo <= 2*10**6*hi < 2*x+1


def atan(d):
    a = F(0)
    for j in range(79, -1, -1):
        a = F(1, 2*j+1)-a/(d*d)
    return a/d


def constants():
    lo = 4*(atan(2)+atan(3))
    hi = lo+4*(F(1, 161*2**161)+F(1, 161*3**161))
    assert 3 < lo < hi and hi*hi < 12
    y = F(1)
    for i in range(10, 0, -1):
        y = 1+y*3/i
    assert y > 20
    assert (15-7) == 8 and (15**2+7) == 8*29
    assert F(1, 4) == F(29, 116) and F(49, 64) > F(3, 4)
    value = lo*S//1
    assert value < hi*S < value+2
    return value


def trig(pi, m):
    # Sine table at multiples of π/M. Horner's rule evaluates the
    # Taylor polynomials times 60! S^60 exactly. The angle error is
    # below 2/S and the final error after rounding below 4/S.
    assert 2**61*S < factorial(61)
    half = m//2
    table = []
    for j in range(half):
        angle = pi*j//m
        re, im, scale = 1, 0, 1
        for k in range(60, 0, -1):
            scale *= k*S
            re, im = scale-angle*im, angle*re
        table.append((re*S//scale, im*S//scale))
    values = []
    for j in range(2*m):
        quadrant, part = divmod(j, half)
        c, s = table[part]
        values.append((s, c, -s, -c)[quadrant])
    return values


def reconstruct(pi, m):
    si = trig(pi, m)
    # G_l represents M g_l. The weight error in units of 1/S is at
    # most (2/M²)·(M−1)·(M²/4)·4+1, hence below 3M per term.
    g = [l*(m-l) for l in range(m)]
    weights = [2*sum(g[l]*si[l*j % (2*m)] for l in range(1, m))//(m*m)
               for j in range(1, m, 2)]
    assert min(weights) > 3*m
    error = 2*m*m
    total = sum(weights)
    coeff = []
    for l in range(m):
        column = sum(si[l*j % (2*m)] for j in range(1, m, 2))
        c = 4*(m-l)*column//(m*m)
        if (m//2)*l % m:
            assert c > 10
        else:
            assert abs(c) < 10
            c = 0
        coeff.append(c)
    dual = sum(v*g[l] for l, v in enumerate(coeff))//m
    # Coefficients cost <10/S each, multiplied by g_l≤M/4.
    dual_radius = 3*m*m
    assert abs(dual-total) <= dual_radius+error
    assert (abs(dual-total)+dual_radius+error)*10**12 < S
    for l in range(2*m+1):
        expected = g[l % m]*(-1)**(l//m)
        assert abs(m*l-expected) <= l*l
        value = sum(a*si[l*j % (2*m)] for j, a in zip(range(1, m, 2), weights, strict=True))
        delta = abs(value*m-expected*S*S)
        assert (delta+m*(error*S+4*total))*10**12 < m*S*S
    return F(total-error, S), F(total+error, S)


def verify_costs(details):
    pi = constants()
    rows = read("margins.csv", "E M weight6 doubled6 single6 necessary sufficient")
    assert [int(row[0]) for row in rows] == sorted(RATES)
    failures = []
    previous = F(0), F(0)
    for row in rows:
        rate, m, d, double, single, minimum, enough = map(int, row)
        assert m == 4*rate
        lo, hi = reconstruct(pi, m)
        stored(d, lo, hi)
        stored(double, 2*lo, 2*hi)
        stored(single, F(8*rate*S, pi+2), F(8*rate*S, pi))
        assert rate <= 2*lo and 2*hi*(pi+2) < 8*rate*S
        assert 0 < minimum <= enough
        n = rate*rate
        assert 25*(n-1)**minimum <= 9*n**minimum
        assert 25*(n-1)**(minimum-1) > 9*n**(minimum-1)
        assert enough-1 < 96*lo*lo <= 96*hi*hi <= enough
        low_ratio, high_ratio = 2*lo/rate, 2*hi/rate
        if low_ratio <= previous[1]:
            assert high_ratio <= previous[0]
            failures.append((rate, "growth"))
        previous = low_ratio, high_ratio
        if rate >= 16 and not (216 < 100*low_ratio and 100*high_ratio < 218):
            assert 100*high_ratio <= 216 or 100*low_ratio >= 218
            failures.append((rate, "ratio"))
        if (rate < 8 and minimum != n) or (rate >= 8 and minimum <= n):
            failures.append((rate, "necessary count"))
        if enough >= 114*n:
            failures.append((rate, "sufficient count"))
        if details:
            print("336", rate, "twice the weight (millionths)", double,
                  "necessary and sufficient shot bounds", minimum, enough)
    return failures


def correlation(rate, u):
    q = F(rate-1, rate+1)
    # Ordinary moments from the geometric series and its derivatives.
    z0 = 1/(1-q)
    z1 = z0*z0
    z2 = 2*z0*z1
    assert q+(1-q)**2*z0 == 1
    assert (1-q)**2*z1 == 1
    assert (1-q)**2*(z1+q*z2) == rate
    h = u/rate
    x, y = (1-h*h)/(1+h*h), 2*h/(1+h*h)
    # Multiply exp(ih)/(1−q exp(ih)) by the conjugate denominator.
    factor = (1-q)**2/((1-q*x)**2+(q*y)**2)
    return q+(x-q)*factor, y*factor


def compare(a, b, target):
    # Sign of sqrt(a)+sqrt(b)−target, deciding exact endpoints.
    if target < 0:
        return 1
    gap = target**2-a-b
    if gap < 0:
        return 1
    value = 4*a*b-gap**2
    return (value > 0)-(value < 0)


def distance(rate, p, q, saved):
    n = rate*rate
    a, b = p*q, (1-p)*(1-q)
    assert compare(a, b, 1-F(2*saved-1, 2*10**6*n)) <= 0
    assert compare(a, b, 1-F(2*saved+1, 2*10**6*n)) > 0
    # Numerically separate affinity values for the finite guesses.
    scale = 1 << 128
    x = isqrt(a*scale**2//1)+isqrt(b*scale**2//1)
    return 1-F(x+2, scale), 1-F(x, scale)


def verify_shots():
    rows = read("shots.csv", "E u v c s positive negative H2_scaled6 chi_scaled")
    expected = {(e, F(u), F(v)) for e in RATES
                for u in (0, "1/4", "1/2", 1, 2, 4)
                for v in (0, F(1, 4*e), "1/3", 1, "3/2")}
    assert len(rows) == len(expected) == 270
    comparisons = {}
    for e, first, second, x, y, pos, neg, h, scaled in rows:
        rate, u, v = int(e), F(first), F(second)
        expected.remove((rate, u, v))
        c, s = correlation(rate, u)
        assert c == F(x) and s == F(y)
        assert c*c+s*s <= 1 and abs(s)*rate <= 1
        a, b = 1-v*v, 2*v
        p, q = [(1+(a*c+sign*b*s)/(1+v*v))/2 for sign in (-1, 1)][::-1]
        assert (p, q) == (F(pos), F(neg))
        assert 0 <= p <= 1 and 0 <= q <= 1
        if not v:
            assert p == q
        if not u and not v:
            assert p == q == 1
            chi = F(0)
        else:
            chi = p*p/q+(1-p)**2/(1-q)-1
        assert chi*rate**2 == F(scaled)
        assert 0 <= rate*(rate-1)*chi <= 4
        # B²=1−p−q+2pq+2√(pq(1−p)(1−q)).
        alpha = p*q*(1-p)*(1-q)
        beta = p+q-2*p*q-s*s
        assert beta <= 0 or 4*alpha >= beta*beta
        lo, hi = distance(rate, p, q, int(h))
        if u == 1:
            assert s*rate == 1
            if v == 1:
                assert beta >= 0 and 4*alpha == beta**2
            comparisons[rate, v] = lo, hi, chi

    assert not expected
    failures = []
    for rate in sorted(RATES):
        regular = comparisons[rate, 1]
        off = comparisons[rate, F(3, 2)]
        dark = comparisons[rate, F(1, 4*rate)]
        if off[1] >= regular[0]:
            assert off[0] >= regular[1]
            failures.append((rate, "affinity shift"))
        if off[2] <= regular[2]:
            failures.append((rate, "squared-difference shift"))
        for factor in (1, 20):
            if factor == 20 and rate < 16:
                continue
            if factor*dark[1] >= regular[0]:
                assert factor*dark[0] >= regular[1]
                failures.append((rate, "nearly dark", factor))
    return failures


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    failures = verify_costs(parser.parse_args().details)+verify_shots()
    print("336 verified 9 rate bounds and 270 binary comparisons. Misses", failures)
