"""Exact one-bit stationary, startup and best possible scores."""

import csv
from fractions import Fraction as F
from itertools import product
from math import floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 10**12
RATES = (F(0), F(1, 50), F(3, 100), F(13, 426), F(7, 200), F(1, 27), F(1, 10), F(1, 2))
PROBS = (F(0), F(1, 256), F(1, 64), F(1, 32), F(1, 16), F(1, 8), F(1, 2), F(1))
GRID = (0, 1, 2, 4, 8, 32, 64)
BLIND = F(7, 12)


def pair(x):
    return x.numerator, x.denominator


def bit(r, p):
    common = 6+13*r+(13-r)*p+6*(1-2*r)*p*p
    a = p*(9+7*r+6*(1-2*r)*p)/common
    b = p*(4+17*r+6*(1-2*r)*p)/common
    return a, b, BLIND+(a-2*b)/8


def startup(r, p):
    flip, den = pair(r)
    stay = den-flip
    chance, size = pair(p)
    base = 5*den*size
    a = b = total = 0
    mass = 1
    result = []
    for t in range(1, 513):
        total = base*total+a-2*b
        if t in (1, 128, 512):
            score = BLIND+F(total, 8*t*mass)
            if t == 1:
                assert score == BLIND
            else:
                result.append(floor(score*UNIT))
        u = 3*(chance*mass+(size-chance)*a)
        v = 2*(chance*mass+(size-chance)*b)
        a, b = stay*u+flip*v, flip*u+stay*v
        mass *= base
    return result


def greatest(predicate):
    yes, no = 0, UNIT+1
    assert predicate(F(0)) and not predicate(F(no, UNIT))
    while no-yes > 1:
        middle = (yes+no)//2
        if predicate(F(middle, UNIT)):
            yes = middle
        else:
            no = middle
    return yes


def optimum(r):
    if 27*r >= 1:
        return 0, 0, floor(BLIND*UNIT)
    a, b, c, e = 1-27*r, 6*(1-2*r), 6+13*r, 13-r
    p = greatest(lambda x: a*c-2*b*c*x-b*(a+e)*x*x >= 0)

    def possible(score):
        z = 8*(score-BLIND)
        return z <= 0 or (a-e*z > 0 and (a-e*z)**2 >= 4*b*(1+z)*c*z)

    return floor(UNIT*a/b), p, greatest(possible)


def grid(r):
    best = None
    above = total = 0
    hazard, den = pair(r)
    for x, y, z, w in product(GRID, repeat=4):
        if x+y+z+w == 0:
            value = BLIND
        else:
            stay = den-2*hazard
            mass = stay*(6*(x+z)**2+13*(x+z)*(y+w)+6*(y+w)**2)
            mass += 25*64*hazard*(x+y+z+w)
            gap = stay*(x*w-6*x*z-14*y*z-6*y*w-6*x*x-13*x*y-6*y*y)
            gap -= 25*64*hazard*(x+y)
            # The other state's signed surplus is -1 minus this one.
            value = BLIND+F(max(0, gap, -mass-gap), 8*mass)
        total += 1
        above += value > BLIND
        if best is None or value > best:
            best, witness = value, (x, y, z, w)
    return total, above, *witness, *pair(best)


def save(filename, header, rows):
    with (ROOT/filename).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    rows, controls = [], []
    for r in RATES:
        for p in PROBS:
            a, b, score = bit(r, p)
            rows.append((*pair(r), *pair(p), *pair(a), *pair(b), *pair(score), *startup(r, p)))
        limits = optimum(r)
        sample = grid(r)
        assert F(*sample[-2:])*UNIT < limits[-1]+1
        controls.append((*pair(r), *limits, *sample))
        print("663", r, limits, sample, flush=True)
    assert len(rows) == 64 and len(controls) == 8
    save("tests.csv", "rn rd pn pd an ad bn bd num den first128 first512", rows)
    save("controls.csv", "rn rd cutoff optimum accuracy total above x y z w num den", controls)


if __name__ == "__main__":
    main()
