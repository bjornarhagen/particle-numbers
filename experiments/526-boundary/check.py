"""Bracket the lower phase centers and replay all reported heights and costs."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
G = 1 << 390
TOL = Q(1, 10**53)
R = Q(5, 2)


def grid(x):
    return floor(x*G)


def series(x, kind):
    a = grid(x)
    assert abs(x) <= 2
    if kind == "exp":
        term = value = G
        for j in range(1, 111):
            term = term*a//(G*j)
            value += term
    else:
        sine = int(kind == "sin")
        term = value = a if sine else G
        for j in range(2+sine, 112, 2):
            term = -term*a*a//(G*G*j*(j-1))
            value += term
    return Q(value, G)


PI = Q(grid(4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                  for d in (2, 3) for j in range(200))), G)
T = 5*PI/4
F = 1/series(T/2, "exp")


def safe(x):
    assert abs(x) > TOL
    return x > 0


def cut(x):
    assert floor(x-TOL) == floor(x+TOL)
    return floor(x)


def budget(n):
    return Q(G, n*isqrt(n*G*G))


PAIRS = ((10000150, 10036838), (10000396, 10037086))
INDICES = ((0, 0), (272, 273), (40067, 40214))


def margins():
    assert factorial(111) > 2**111*G
    assert safe(Q(".14037")-F)
    assert 147*10000150-36688*40067 == 43954
    n, N = PAIRS[1]
    assert 147*n-(N-n)*40067 == -18
    assert 272*N-273*n == -20716
    k, K = n/R, N/R
    for d in (1030, 1045, 1090):
        v = Q(d, 10**6)
        z = PI*(1/K+v/(4*k))
        assert safe(400*PI/z-40068**2)
        assert safe(40069**2-400*PI*(1+1/z))
        alpha = PI*(2*(1-Q(n, N))-v)
        assert 0 < alpha < Q(".02")
        h = max(abs(v+u-Q(U*n, N)) for u, U in INDICES)
        assert h < (Q(".001047") if d == 1045 else Q(".001092"))
        cap = (Q(".14037")*PI*h/(4*k)+2/k**2
               +Q(".02")*Q(".032")**2/(4*R**2*(k-Q(".25"))))
        assert safe((Q(".93") if d == 1045 else Q(".97"))-cap/budget(N))


def bracket(t, alpha, target, k, beta):
    def phase(y):
        return k*y+alpha*series(y/R, "cos")-target

    assert safe(-phase(t)) and safe(phase(t+beta))
    assert safe(4-T-t-beta-2/k)
    return (F*series(-(t+beta)/2, "exp"),
            F*series(-t/2, "exp")*(1+2/k**2))


def data(n, N, d):
    k, K = n/R, N/R
    eps, E = budget(n), budget(N)
    assert n >= 10**7 and n % 2 == N % 2 == 0
    shift = Q(d, 1000000)
    alpha = PI*(Q(2*(N-n), N)-shift)
    assert 0 < alpha < Q(".023")
    assert PI-alpha > 3*(1+Q(".25")/k)
    heights, costs, lower, blocked = [], [], [], []
    for u, U in INDICES:
        y = PI*(Q(u, 1)+Q(2*n, N)+shift)/k
        Y = PI*(U+2)/K
        assert 0 < max(y, Y) < Q(".032")
        B = series(-(T+Y)/2, "exp")
        A = series(-(T+y)/2, "exp")
        h = series(-(2*T+y+Y)/4, "exp")
        beta = alpha*(y/R)**2/(2*k-Q(".5"))
        L, H = bracket(y, alpha, PI*(u+2), k, beta)
        lo, hi = B, B*(1+2/K**2)
        c = max((abs(h-A)+2/k**2+beta/2)/eps, (abs(h-B)+2/K**2)/E)
        g = (abs(B-A)-2/k**2-2/K**2-beta/2)/(eps+E)
        assert safe(c-max(abs(h-L), abs(h-H))/eps)
        assert safe(c-max(abs(h-lo), abs(h-hi))/E)
        assert safe(max(lo-H, L-hi)/(eps+E)-g)
        assert safe(F-h)
        heights.append(h)
        costs.append(c)
        lower.append(g)
        blocked.append(safe(max(lo-H, L-hi)-(eps+E)))
    raw = 400*PI*F/(F-heights[0])
    m = isqrt(floor(raw))
    assert safe(raw-m*m) and safe((m+1)**2-raw)
    q = isqrt(m)
    if d in (0, 900, 1200, 2090):
        stop = safe(max(lower)-1)
        assert stop == any(blocked)
        return (n, N, d, m, q, *(cut(g*10**9) for g in lower), int(stop))
    fits = m == 40068 and q == 200 and safe(1-max(costs))
    assert fits or blocked[-1]
    return (n, N, d, m, q, *(cut(h*10**30) for h in heights),
            *(-cut(-c*10**9) for c in costs), int(fits))


def verify(filename, columns, expected, count, verbose):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == len(expected) == count
    for row, result in zip(rows, expected):
        assert row == result, (row, result)
        if verbose:
            print(filename, *row)
    print("526", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    tests = [data(n, N, d) for n, N in PAIRS
             for d in ((1000, 1045, 1090) if n == 10000150 else (1030, 1045, 1090))]
    controls = [data(n, N, d) for n, N in PAIRS for d in (0, 900, 1200, 2090)]
    verify("tests.csv", "n N d m q b0 b1 b2 cost0 cost1 cost2 shared",
           tests, 6, args.details)
    verify("controls.csv", "n N d m q lower0 lower1 lower2 blocked",
           controls, 8, args.details)
