"""Bound a stationary two-mask intensity comparison."""

import csv
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MASS = F(2*comb(8, 4), 4**4)
POWER = F(2*comb(16, 8), 4**8)
SCALE = 10**15


def cost(m):
    h, t = F(1, m), F(32, m)
    tail = h*t*MASS/(1-t*t)
    extra = (2*tail*MASS+tail**2*t/h)/POWER
    response = F(1001, 1000)*(1+extra)/(1-F(1002, 1000)*t*t)
    rho = response-1+F(1, 10**5)
    return MASS*POWER*h*h, rho


def tests():
    for m, p, sign in product(range(80, 257), (0, 1, 5), (-1, 1)):
        unit, rho = cost(m)
        loss = F(p, 100)+rho*(1+F(p, 100))
        worst = min(sign*((a+F(sign, 40))**2-a*a)
                    -loss*((a+F(sign, 40))**2+a*a)
                    for a in (F(1, 10), F(1, 5)))
        result = (SCALE*unit*worst)//1
        yield m, p, sign, -(-rho*10**12//1), result, int(result > 3*10**7)


def controls():
    unit, rho = cost(128)
    gains = [(1, 1), (0, 1), (1, 0), (1, -1), (1, F(1, 4)), (0, 0)]
    for j, a20, sign in product(range(6), (2, 3, 4), (-1, 0, 1)):
        a = F(a20, 20)
        x = gains[j][0]*a*a
        y = gains[j][1]*(a+F(sign, 40))**2
        center = unit*(y-x)
        error = unit*rho*(abs(x)+abs(y))
        yield j, a20, sign, (SCALE*(center-error))//1, -(-SCALE*(center+error)//1)


def save(file, names, rows):
    values = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(names.split())
        out.writerows(values)
    print(file, len(values), values[0], values[-1])


if __name__ == "__main__":
    save("tests.csv", "m p sign radius12 minimum15 pass", tests())
    save("controls.csv", "mode A20 sign lo15 hi15", controls())
