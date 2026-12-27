"""Audit the constants in the all-time estimate using exact fractions."""

import csv
from fractions import Fraction as Q
from math import ceil, factorial, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNITS = 10**12
GAINS = (Q(0), Q(1, 64), Q(1, 32), Q(4, 127), Q(1, 24), Q(3, 64), Q(1, 16))


def check_identities():
    # Both reduced polynomials are quadratic in f and q. Divide by a,
    # set f=1 and check three q values. Homogeneity covers f=0 as well.
    for q in (-1, 0, 2):
        b = 2+q
        g = 1+q
        derivative = -2*q*b
        assert b*b-4 == -derivative-q*q
        assert 2*(g*g-1) == -derivative


def atan_box(n):
    terms = [Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(6)]
    return sum(terms), sum(terms[:-1])


def verify_bounds():
    check_identities()
    # Machin formula and alternating Taylor bounds.
    lo, hi = atan_box(5)
    left, right = atan_box(239)
    h = Q(1, 512)
    w = Q("1.415")
    assert Q("1.414")**2 < 2 < w*w
    assert 16*lo-4*right > Q("2.22")*w
    assert 16*hi-4*left < (Q("2.23")-h)*Q("1.414")
    c, C = Q(".999"), Q("1.001")
    a, A = Q("1.996"), Q("2.005")
    rho = Q("1.005")
    assert a <= 2*c*c and 2*C*C < A and A/a < rho
    all_force = 4*rho*(Q(".0325")+Q(".03")/(1-rho/16))
    assert 2*C*all_force < Q(".53")
    assert Q(".53")*h*w < min(1-c*c, C*C-1)
    assert Q(".27")*w/(1+c) < Q(".192")
    assert (2*C+Q(".53")*h/c**2)**2+2 < Q("2.46")**2
    # Integral lengths, decay, and the q bounds up to the first echo.
    g = Q(1, 32)
    r = Q(".177")
    assert r*r > g
    u, v = Q(".295"), Q(".283")
    assert 3*u**2 > 2*Q(".13") and 3*v**2 > 2*Q(".12")
    p, q, tail = Q(".591"), Q(".568"), Q(".11")
    assert p*p > A*A*Q(".13")*2/3 and q > A*v
    decay = a*(Q("2.22")-h)
    assert sum(decay**i/factorial(i) for i in range(14)) > 82
    assert q/82+r*q+2*r*A*q*h < tail
    assert (p/82**2)**2+tail*tail < Q(".0122")*c
    assert p*p+q*q < Q(".68")*c
    assert p*p*(h+1/(2*a)) < Q(".089")
    assert q*q*(h+1/(2*a))+tail*tail*h < Q(".082")
    assert Q(".171")*Q("2.46") < Q(".421")
    # Rotating-frame forcing errors in units of h^2.
    scale = 2*(Q(".13")+Q(".12")*(1+g))
    assert scale*w < Q(".72")
    assert scale*Q(".192") < Q(".098")
    phase = 2*w*Q(".192")*((Q(".13")+g*Q(".12"))*Q("2.23")+Q(".12")*h)
    assert phase < Q(".163")
    assert 2*C*4*g*(v*q+Q(".082")) < Q(".061")
    common = sum(map(Q, (".421", ".061", ".163", ".098")))
    assert Q(".26")+h*(common+Q(".68")+Q(".72")) < Q(".27")
    assert Q(".0275")*h/4 < Q(".00002")
    assert common+Q(".0122")+Q(".00002") < 38*Q(".02")
    # Bound later motion by the integral of squared endpoint displacements.
    cost = 2*C/Q(".02")
    base = 4*rho**3*g*g*Q(".03")/(1-rho*g)
    extra = 4*rho*g*q*q/(2*a)+Q(".0122")/a
    assert cost*base < Q(".0125") and cost*extra < Q("1.7")
    # General control gains. L1 contraction and vanishing later L2 tail.
    assert (1+2*rho)/4 < 1 and rho/16 < 1


def tests():
    for n in (512, 1024, 2048, 4096, 8192, 16384, 32768):
        first = Q(38, n)
        later = Q(".0125")+Q("1.7")/n
        left = Q(1, 8)-first-later
        yield n, ceil(UNITS*first), ceil(UNITS*later), floor(UNITS*left), int(left > Q(".01"))


def controls():
    for g in GAINS:
        for k in (1, 2, 3, 4, 8, 16, 0):
            gain = g*(1-(-g)**k)/(1+g) if k else g/(1+g)
            margin = min(4*gain, Q(1, 2)-12*gain)
            yield (g.numerator, g.denominator, k, round(gain*UNITS), floor(margin*UNITS),
                   int(margin > Q(".01")), int(margin > Q(".123")))


def write(name, header, rows):
    with (ROOT/(name+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    verify_bounds()
    bounds = list(tests())
    limits = list(controls())
    print("First bound", bounds[0], "gain controls", len(limits))
    write("tests", "N first later margin certified", bounds)
    write("controls", "numerator denominator k gain margin low high", limits)
