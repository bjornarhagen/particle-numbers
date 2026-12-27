"""Possible reports of |y_t+y_x| on the ring at t=1/10."""

import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
COUNTS = (1, 2, 5, 13, 34, 144, 1597, 10**6, 10**12, 10**18)
S = 10**95
TURN = 10**6
REPORT = 10**9
EPS = Q(1, 10**44)  # Bound on error of the squared reading.
FIELDS = ("n", "other", "sites", "profile", "bias_nano",
          "r0", "r1", "r2", "r3", "q0", "q1", "q2", "q3", "first", "answer")


def atan(n):
    return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(80))


TAU = (32*atan(5)-8*atan(239))*S//1


def endpoint(a, w):
    """exp((a+iw)/10) by a complex Taylor series on a fixed grid."""
    assert abs(w) < 2*10**18
    x = a*S//10
    y = (w*S//10+TAU//2) % TAU-TAU//2
    assert abs(x)+abs(y) < 4*S
    # Machin's formula gives less than two grid units of period
    # error including flooring. After reduction the exponent error
    # is below 10^-76. Rounding each term costs <2 units, amplified
    # by at most exp(4). The tail is at most exp(4)*4^101/101!.
    # Thus the error in the exponential is below 10^-68.
    u, v = f, g = S, 0
    for j in range(1, 101):
        u, v = (u*x-v*y)//(j*S), (v*x+u*y)//(j*S)
        f, g = f+u, g+v
    return Q(f, S), Q(g, S)


def integral(a, w):
    if a == w == 0:
        return Q(1, 10), Q(0)
    u, v = endpoint(a, w)
    den = a*a+w*w
    assert den >= Q(9, 100)
    return ((u-1)*a+v*w)/den, (v*a-(u-1)*w)/den


def mul(z, w):
    a, b = z
    x, y = w
    return a*x-b*y, a*y+b*x


@lru_cache(None)
def square(q):
    """Integrate h as two complex exponentials, then cube by convolution."""
    assert Q(15, 100) <= q <= 5*10**17
    x, y = -1, q
    h = [(1, (Q(1, 2), 1/(2*q))), (-1, (Q(1, 2), -1/(2*q)))]
    hh = [(j+k, mul(z, v)) for j, z in h for k, v in h]
    hhh = [(j+k, mul(z, v)) for j, z in h for k, v in hh]
    for terms, decay, weight in [(h, Q(0), Q(17, 16)), (hhh, Q(-1, 2), -1)]:
        coeff = {}
        for j, z in terms:
            a, b = coeff.get(j, (0, 0))
            coeff[j] = (a+z[0], b+z[1])
        for j, z in coeff.items():
            u, v = mul(z, integral(decay, (j-1)*q))
            x, y = x+weight*u, y+weight*v
    # Total coefficient norm < (1+1/q)^3 + 17(1+1/q)/16 < 500.
    # Every nonzero complex denominator has magnitude >= .3.
    # Multiplying the resulting error by twice the reading (<2e18)
    # still costs less than EPS.
    return x*x+y*y


@lru_cache(None)
def measure(q, bias):
    z = square(q)
    a = isqrt(z*REPORT**2//1)
    assert Q(a, REPORT)**2 < z-EPS and z+EPS < Q(a+1, REPORT)**2
    return a+bias


@lru_cache(None)
def invert(r):
    target = Q(r, REPORT)**2
    lo = max(150000, r//1000-2*TURN)
    hi = r//1000+2*TURN
    assert square(Q(lo, TURN))+EPS < target < square(Q(hi, TURN))-EPS
    while hi-lo > 1:
        mid = (lo+hi)//2
        z = square(Q(mid, TURN))
        assert abs(z-target) > EPS
        if z < target:
            lo = mid
        else:
            hi = mid
    return lo


def decision(q, sites):
    if sites == 4 and q < 256000:
        return 0
    return (5*q+TURN)//(2*TURN)


def row(n, delta, label, bias, other=""):
    sites = len(delta)
    slopes = [abs(Q(2*n, 5)+Q(d, 1000)) for d in delta]
    reports = [measure(q, bias) for q in slopes]
    estimated = [invert(r) for r in reports]
    first = decision(estimated[0], sites)
    answer = decision(Q(sum(estimated), sites), sites)
    pad = [""]*(4-sites)
    return [n, other, sites, label, bias, *reports, *pad,
            *estimated, *pad, first, answer]


def generate():
    tests, controls = [], []
    for n in COUNTS:
        for harmonic, label in [(0, "pure"), (2, "+two"), (-2, "-two"),
                                (3, "+three"), (-3, "-three")]:
            d = [0]*3
            if abs(harmonic) == 2:
                d = [104*harmonic, -52*harmonic, -52*harmonic]
            if abs(harmonic) == 3:
                d = [40*harmonic]*3
            for bias in (-100000, 0, 100000):
                tests.append(row(n, d, label, bias))
    for n in (0, 1, 5, 10**12):
        for sign, label in [(1, "+two"), (-1, "-two")]:
            for bias in (-100000, 0, 100000):
                controls.append(row(n, [208*sign, -208*sign]*2, label, bias))
    for n in COUNTS:
        controls.append(row(n, [200]*2, "opposite", 0, n+1))
    controls.append(row(0, [-249, 249, 249], "zero_one", 0, 1))
    return tests, controls


if __name__ == "__main__":
    for name, rows in zip(("tests", "controls"), generate()):
        with (HERE/(name+".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(rows)
        print(name, len(rows), "first wrong", sum(r[-2] != r[0] for r in rows),
              "mean wrong", sum(r[-1] != r[0] for r in rows if not r[1]))
