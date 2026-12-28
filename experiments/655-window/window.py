"""Exact probability masses around a rounded parity average."""

import csv
import math
from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 4000
SIZE = 2*GRID+1
ERRORS = ((0, 0), (1, 2), (11, 12), (42, 40), (52, 50), (1, 2))
FIELDS = "H n budget den lowA highA lowB highB lower upper".split()


def destination(i, bit):
    u = 19*i+GRID*bit
    return GRID+(1 if u >= 0 else -1)*((abs(u)+10)//20)


TARGETS = [(destination(i, 1), destination(i, -1)) for i in range(-GRID, GRID+1)]


def advance(a, hazard):
    # The B distribution is the reflection of A by odd rounding.
    updated = [0]*SIZE
    for mass, (plus, minus) in zip(a, TARGETS):
        if mass:
            updated[plus] += 3*mass
            updated[minus] += 2*mass
    return [(100-hazard)*x+hazard*y for x, y in zip(updated, reversed(updated))]


def categories(prefix, den, n, index):
    e, f = (F(k, 1000) for k in ERRORS[index])
    assert e < F(1, 16)
    tail = F(19, 20)**n
    radius = tail+(1-tail)*(F(10, GRID)+5*f*f+(F(10, 256) if index == 5 else 0))
    width = radius+2*e
    first = math.ceil(GRID*(F(1, 8)-width))
    last = math.floor(GRID*(F(1, 8)+width))

    def before(i):
        return prefix[max(0, min(SIZE, GRID+i))]

    a0 = before(first)
    a1 = den-before(last+1)
    b0 = den-before(1-first)
    b1 = before(-last)
    unknown_a, unknown_b = den-a0-a1, den-b0-b1
    assert min(unknown_a, unknown_b) >= 0
    common = 52*a0+72*a1+88*b0+48*b1
    low = common+40*(unknown_a+unknown_b)
    high = common+84*unknown_a+96*unknown_b
    return a0, a1, b0, b1, low, high


def rows(hazard):
    a = [0]*SIZE
    a[GRID] = 1
    for n in range(129):
        if n:
            a = advance(a, hazard)
        den = 500**n
        assert sum(a) == den
        if hazard and n not in (32, 64, 96, 128):
            continue
        cumulative = list(accumulate(a, initial=0))
        for i in range(len(ERRORS)):
            yield hazard, n, i, den, *categories(cumulative, den, n, i)


def save(name, hazards):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        for h in hazards:
            writer.writerows(rows(h))


if __name__ == "__main__":
    save("tests.csv", (0,))
    save("controls.csv", (2, 10, 50))
