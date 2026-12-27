"""Worst-case costs of the calibrated comparison in wave-deficit units."""

import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = (1024, 1536, 2048, 3072, 4096, 8192)
RADII = (0, 1, 2, 4)
K = F(436, 219)
SCALE = 10**12


def error(n, t):
    return F(72, 100)*t**4*F(96, n)**2


def bound(n, r, p, z):
    rho, gain, angle = F(r, 1024), F(p, 2000), F(z, 1000)
    earlier = F(5, 8)+rho
    later = F(3, 2)+rho
    reference = F(1, 128)
    # Fixed coefficient removes the diagonal term at nu=31/64.
    slope = F(3, 4)-K*F(5, 16)
    assert slope*F(31, 64) == (K-1)/16
    shape = 3*slope/64
    timing = 3*(1+K)*rho/4
    direction = 3*angle/4
    wave = error(n, later)+3*K*error(n, earlier)
    total = 1+3*K
    bias = (1+gain)*total*(2*reference**2+error(n, reference))
    mismatch = gain*(3*later/4+F(9, 16)+3*K*(earlier/4+F(1, 16))+wave)
    return F(1, 32)-sum((shape, timing, direction, wave, bias, mismatch, total/1000))


def tests():
    for args in product(N, RADII, (0, 1, 4), (0, 1, 5)):
        yield args+((SCALE*bound(*args))//1,)


def controls():
    for n, r in product(N, RADII):
        rho = F(r, 1024)
        single = F(3, 2)*(F(3, 2)-rho)*F(15, 32)
        cost = error(n, F(3, 2)+rho)
        high = F(1, 4)-2*cost
        low = F(3, 4)*single-F(1, 64)-F(5, 4)*cost
        yield n, r, (SCALE*high)//1, (SCALE*low)//1


def save(name, fields, data):
    rows = list(data)
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print(name, len(rows), rows[0], rows[-1])


if __name__ == "__main__":
    save("tests.csv", "n r p z margin12", tests())
    save("controls.csv", "n r higher12 lower12", controls())
