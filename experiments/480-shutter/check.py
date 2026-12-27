"""Verify 480 by moment integration, ratio inversion and a half-angle identity."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**205


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def square(x):
    return times(x, x)


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def sincos(x):
    z = times(x, frac(1, 32))
    assert max(map(abs, z)) < SCALE//4
    v = minus(square(z))
    s = c = us = uc = frac(1)
    for j in range(1, 19):
        us = times(us, v, frac(1, 2*j*(2*j+1)))
        uc = times(uc, v, frac(1, 2*j*(2*j-1)))
        old_s, old_c = s, c
        s, c = plus(s, us), plus(c, uc)
    s = times(z, (old_s[0], s[1]))
    c = (old_c[0], c[1])
    for _ in range(5):
        s, c = times(frac(2), s, c), plus(square(c), minus(square(s)))
    return s, c


def coefficient():
    t = Q(1, 20000)
    # Enclose exp(-t) by bounding the reciprocal's positive series.
    total = sum(t**j/factorial(j) for j in range(15))
    tails = (1/(total+2*t**15/factorial(15)), 1/total)
    values = []
    for et in tails:
        # Integrate 4(1-s)^3 exp(-t*s) by parts at both endpoints.
        moment = 4/t-12/t**2+24/t**3-24*(1-et)/t**4
        values.append(Q(149980000)+Q(21, 32)-Q(3, 16)*moment)
    lo, hi = sorted(values)
    assert 149980000 < lo < hi < 149980001
    return lo, hi


def verify_guards():
    low = Q(149980000)
    high = low+1
    k = Q(4*10**11)
    t = Q(1, 10000)
    rho = Q(1000001, 1000000)
    assert (k-Q(1, 4))*rho > k and k+Q(2, 5) < k*rho
    # H exponential derivatives through third order.
    d = Q(17, 32)*t**3
    assert d+3*d*d+d**3 < t**3
    assert t+7*t**3 < 1
    assert Q(21, 32)+1+Q(1, 4) < 2
    assert (Q(5, 64)+Q(17, 16)+Q(17, 128)+Q(1, 4))*t+2*t**3 < 1
    assert (t/2+2*t**3)/32 < 1
    parts = (24*rho**4/(16*k*t**4), 73*rho**3/16, (52+73)*rho**3/(8*k*t**3),
             rho*rho/(2*t), (17+Q(5, 8))*rho/(2*t),
             (Q(1, 2)+Q(1, 16)/k)*rho*rho)
    assert all(x < h for x, h in zip(parts, (37501, 5, 41, 5001, 90001, 1)))
    assert sum(parts)+81000 < 220000 < low*Q(15, 10000)
    assert (115*rho**2+10) < 130*(1-Q(1, 1000)/k)
    assert (1-Q(13, 1000)/k)**3*102**2 > 10000
    assert 51*13*rho < 670 and (1850+67)*5 < 9600
    assert low/rho**2-220000/k > 14*10**7
    assert high*rho**2+220000/k < 16*10**7
    assert 14*10**7-2*10**5/k > 10**8
    assert 8*10**5 < 10**6 < low/100 and 10**5 < low/1000
    # Same-site collision bounds and shutter leakage.
    assert 32 > 31*rho**3 and 31*low > 1000*2*220000
    cost = Q(220000)*(1+rho**3)/low
    assert Q(4, 5)-cost > Q(79, 100) and Q(2, 5)*rho*(1+rho)+cost < Q(81, 100)
    quartic = Q(5, 2)/t**2-30/(8*k*t**3)-11/(2*t)-4
    assert quartic*t*t > Q(249, 100)
    assert (high+220000/k)*t*t < Q(1501, 1000)
    assert 4*Q(2, 5)*(quartic-high-220000/k) > Q(81, 100)*high
    assert Q(150000000)/low < Q(1001, 1000)**2
    assert Q(5, 2)*Q(1001, 1000)*Q(51, 100)*Q(15, 10000) < Q(2, 1000)


def ratio_root(r):
    # All needed square roots are between 0 and 2.
    if r == 1:
        return Q(1), Q(1)
    assert 0 < r < 4
    lo, hi = 0, 2*SCALE
    target = r.numerator*SCALE**2
    while hi-lo > 1:
        m = (lo+hi)//2
        if m*m*r.denominator < target:
            lo = m
        else:
            hi = m
    return Q(lo, SCALE), Q(hi, SCALE)


def down(x, places=9):
    a, b = [(v*10**places)//1 for v in x]
    assert a == b
    return a


def nearest(x):
    a, b = [(v+Q(1, 2))//1 for v in x]
    assert a == b
    return a


def observation(n, a, b):
    corrections = [(0, 0), (52, -26), (-52, 26), (30, 30), (-30, -30)]
    k = Q(2*n, 5)
    estimates = []
    for shift in corrections[a]:
        local = n+Q(shift, 100)
        p = Q(2, 5)*local
        ratio = (1-b/(1250*k))/(1+b*p*p/(125*k**3))
        estimates.append([local*q-n for q in ratio_root(ratio)])
    first, other = estimates
    mean = [(x+2*y)/3 for x, y in zip(first, other)]
    row = (n, a, b, down(mean), down(first), n+nearest(mean), n+nearest(first))
    return row, max(map(abs, mean)) < Q(312, 1000)


def endterm(n, C, pi):
    k = Q(2*n, 5)
    half = k/10000
    turns = (half*SCALE*2/sum(pi)+Q(1, 2))//1
    reduced = plus(frac(half.numerator, half.denominator), times(frac(-turns), pi))
    assert max(map(abs, reduced)) < 2*SCALE
    sine2 = square(sincos(reduced)[0])
    assert sine2[0] > 0
    coeff = -24*k**3/(2*half)**4
    return coeff*Q(sine2[1], SCALE)/C[0], coeff*Q(sine2[0], SCALE)/C[1]


def controls(n, C, pi):
    k = Q(2*n, 5)
    need = 100*k**3
    bits = 0
    while 2**bits*C[1] < need:
        bits += 1
    assert 2**bits*C[0] >= need
    order = 0
    while True:
        # The absolute remainder is bounded by the first discarded moment.
        size = Q(9, 2*20000**(order+1)*factorial(order+5))
        if size*1000*k <= C[0]:
            break
        assert size*1000*k > C[1]
        order += 1
    errors = []
    for x in (Q(150000000), Q(149980000), Q(149980000)+Q(15, 32)):
        lo = ratio_root(x/C[1])[0]
        hi = ratio_root(x/C[0])[1]
        errors.append((n*(lo-1), n*(hi-1)))
    allowance = Q(1, 500)
    early, velocity, initial = errors
    good = early[0]-allowance > 10**7 and velocity[1]+allowance < -1000
    if n <= 10**13:
        good &= max(map(abs, initial))+allowance < Q(1, 2)
    else:
        good &= initial[1]+allowance < Q(-1, 2)
    tail = endterm(n, C, pi)
    good &= -Q(251*10**6, n) < tail[0] <= tail[1] < 0
    return (n, bits, order, *map(down, errors), down(tail, 15)), good


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n a b shift first call alone", 90)
    table2 = table("controls.csv", "n bits order leading velocity start tail", 6)
    verify_guards()
    C = coefficient()
    pi = times(frac(4), plus(arc(2), arc(3)))
    misses = []
    for power, expected in [(12, 96), (13, 106), (14, 116), (15, 126), (16, 135), (18, 155)]:
        n = 10**power
        for a in range(5):
            for b in range(-1, 2):
                row, ok = observation(n, a, b)
                assert next(tests) == row
                if not ok or row[-2:] != (n, n+(0, 1, -1, 0, 0)[a]):
                    misses.append(("estimate", n, a, b))
                if details and power in (12, 18):
                    print("480 estimate", *row)
        row, ok = controls(n, C, pi)
        assert next(table2) == row
        if not ok or row[1:3] != (expected, 1 if power < 18 else 2):
            misses.append(("cost", n, row))
        if details:
            print("480 omissions", *row)
    print("480 verified all guards, 90 estimates and 6 calibration rows.")
    print("480 C in billionths", down(C), "forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
