"""Signed wave-kernel intervals at three stages of the same experiment."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
M = (96, 104, 112, 120, 128, 136, 144, 152, 160, 192, 224, 256, 384, 512)
L = F(2*comb(8, 4), 4**4)
P = F(2*comb(16, 8), 4**8)
R3 = F(2*comb(24, 12), 4**12)
UNIT = 10**15


def kernel(a, b):
    # K and K' at the midpoint. Bound |K''| by 1/2 throughout.
    assert 0 <= a <= b <= 5
    y, d = (a+b)/2, (b-a)/2
    term, slope, value = F(1), F(0), F(1)
    for j in range(1, 19):
        slope -= term/j
        term *= -y/(j*j)
        value += term
    slack = F(1, 10**18)
    radius = slack+d*(abs(slope)+slack)+d*d/4
    return value-radius, value+radius


def tail(h, t):
    coeff = F(42, 100)
    chi = coeff*h*t
    cube = R3+3*chi*P+3*chi**2*L+chi**3*t/h
    limit = (L+16*F(".225")**2*cube
             +F("1.05")*F(".002001")*(1+chi)*L)/2
    assert limit < coeff
    zeta = h*h*L*P/10
    assert zeta < F(".001")
    excess = (2*L*coeff*F("22.25")*h*h+coeff**2*h*t**3/3)/P
    growth = (1+zeta)*(1+excess)+(3+zeta)*zeta*t*t
    assert growth < 2
    return growth-1+zeta


@lru_cache(None)
def bounds(m, p, when):
    h = F(1, m)
    u, v = when-h/2, when+h/2
    error = tail(h, v)*(1+F(p, 100))
    entries = []
    for sign, start, end, near, far in ((-1, F("1.75"), F("6.25"), 10, 14),
                                        (1, F("17.75"), F("22.25"), 4, 8)):
        assert u >= (end+far)*h
        a = ((u-end*h)**2-(far*h)**2)/2
        b = ((v-start*h)**2-(near*h)**2)/2
        weights = [sign*k*(1+F(i*p, 100)) for k in kernel(a, b) for i in (-1, 1)]
        entries.append((min(weights)-error, max(weights)+error))
    return entries


def margin(m, p, time, sign, want):
    j = 0 if want > 0 else 1
    c, d = (want*x[j] for x in bounds(m, p, time))
    offset = F(sign, 40)
    positions = [F(1, 10), F(1, 5)]
    if c+d > 0:
        vertex = -d*offset/(c+d)
        if positions[0] < vertex < positions[1]:
            positions.append(vertex)
    low = min(c*a*a+d*(a+offset)**2 for a in positions)
    return (UNIT*L*P*low/m**2)//1


def tests():
    for m, p, sign in product(M, (0, 1, 5), (-1, 1)):
        old = margin(m, p, F(63, 2*m), sign, sign)
        new = margin(m, p, F(14, 5), sign, -sign)
        yield m, p, sign, old, new, int(min(old, new) > 10**7)


def controls():
    for i, sign in product(range(140, 301), (-1, 1)):
        t = F(i, 100)
        yield i, sign, margin(128, 1, t, sign, 1), -margin(128, 1, t, sign, -1)


def save(file, names, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(names.split())
        out.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "m p sign early15 reversed15 pass", tests())
    save("controls.csv", "i sign lo15 hi15", controls())
