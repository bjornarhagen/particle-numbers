"""Compute recurrence bounds and near-separatrix intensity periods."""

import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def primitive(k, x):
    """Integral from 0 to x of (1-u²)^k, by direct binomial expansion."""
    return sum((-1)**i*comb(k, i)*x**(2*i+1)/(2*i+1) for i in range(k+1))


def bounds():
    for n, p, q in product((4, 5, 8, 10), (2, 4, 6), (2, 4, 8, 16)):
        a = F(1, 10**p)
        r = a/2**q
        width = a*a/16
        radius = F(1415, 1000)*a+r
        assert 2*r < a and width < radius < F(1, 4)
        jacobian = ((1+4*radius)/(1-4*radius))**((n+1)//2)
        # The common volume of the unit (2n-1)-ball cancels.
        cap = radius**(2*n)*(primitive(n-1, F(1))-primitive(n-1, width/radius))
        slab = 2*r**(2*n)*primitive(n, min(width/r, F(1)))
        ratio = jacobian*cap/slab
        assert ratio > 1
        yield n, p, q, int(width < r), ceil(ratio)


def agm(x, y):
    for _ in range(24):
        if abs(x-y) < D("1e-55"):
            return (x+y)/2
        x, y = (x+y)/2, (x*y).sqrt()
    raise ArithmeticError("AGM did not converge")


def controls():
    with localcontext() as ctx:
        ctx.prec = 64
        pi = D("3.141592653589793238462643383279502884197169399375105820974944592")
        for q, s in product((4, 8, 12, 16, 24, 32, 40, 52), (-1, 1)):
            eps = D(2)**(-q)
            top = 1+eps*(2 if s > 0 else -1)
            period = D(2).sqrt()*pi/agm(top.sqrt(), eps.sqrt())
            ratio = period/(D(2).sqrt()*(16/eps).ln())
            yield q, s, round(period*10**10), round(ratio*10**10)


def save(name, header, data):
    rows = list(data)
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)
    print(name, len(rows), "rows", rows[0], rows[-1])


if __name__ == "__main__":
    save("tests.csv", "n p q clipped bound", bounds())
    save("controls.csv", "q s period ratio", controls())
