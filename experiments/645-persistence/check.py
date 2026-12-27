"""Independent rational checks by directed roots and direct margin evaluation."""

import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 10**12


def root(x):
    scaled = x*SCALE*SCALE
    return F(isqrt(scaled.numerator//scaled.denominator)+1, SCALE)


def circle():
    # pi/4 = atan(1/2)+atan(1/3).
    lower = upper = F(0)
    for x in (F(1, 2), F(1, 3)):
        series = [(-1)**k*x**(2*k+1)/(2*k+1) for k in range(9)]
        lower += 4*sum(series[:8])
        upper += 4*sum(series)
    return lower, upper


def quadratic_checks():
    # Coefficients of f^2, fq, q^2. q=q, b=2f+q, g=f+q.
    def mul(u, v):
        x, y = u
        a, b = v
        return x*a, x*b+y*a, y*b

    f, b, g, q = (1, 0), (2, 1), (1, 1), (0, 1)
    for ff, bb, gg, qq, qb in zip(mul(f, f), mul(b, b), mul(g, g), mul(q, q), mul(q, b)):
        assert bb+qq == 4*ff+2*qb
        assert gg == ff+qb


def proof():
    quadratic_checks()
    H = F(1, 512)
    omega = root(2)
    low, high = circle()
    interval = low/omega
    period = high*omega/2
    assert F(222, 100) < interval and period+H < F(223, 100)
    cm, cp = F(999, 1000), F(1001, 1000)
    lower, upper = 2*cm**2, 2*cp**2
    a, b, ratio = F(499, 250), F(401, 200), F(201, 200)
    assert a <= lower and upper <= b <= a*ratio
    # Global positivity and closed clock bound.
    source = F(13, 100)+F(12, 100)/(1-ratio/16)
    assert 2*cp*ratio*source < F(53, 100)
    assert F(53, 100)*H*omega < 1-cm**2 < cp**2-1
    assert F(27, 100)*omega < (1+cm)*F(192, 1000)
    assert (1+2*ratio) < 4 and ratio < 16
    # Lower bound exp(x) by the binomial inequality.
    x = a*(F(222, 100)-H)
    assert (1+x/1024)**1024 > 82
    g = F(1, 32)
    r = root(g)
    A, B = root(F(13, 150)), root(F(2, 25))
    assert r < F(177, 1000) and A < F(295, 1000) and B < F(283, 1000)
    p, q = F(591, 1000), F(71, 125)
    assert A*b < p and B*b < q
    z = F(11, 100)
    assert q*(F(1, 82)+F(177, 1000)*(1+2*b*H)) < z
    end = F(122, 10000)
    assert (p*p+q*q)/cm < F(68, 100) and ((p/82**2)**2+z*z)/cm < end
    span = H+1/(2*a)
    assert p*p*span < F(89, 1000)
    assert q*q*span+H*z*z < F(82, 1000)
    factor = root(2+(2*cp+H*F(53, 100)/cm**2)**2)
    assert factor < F(246, 100) and 246*171 < 421*100
    # Bounds expressed in thousandths of h^2.
    sizes = F(13, 100), F(12, 100), F(3, 800)
    assert 2*sum(sizes)*omega*1000 < 720
    assert 2*sum(sizes)*192 < 98
    distances = (F(223, 100), H, F(223, 100))
    weighted = sum(w*t for w, t in zip(sizes, distances))
    assert 384*weighted*F(1415, 1000) < 163
    assert 8*cp*g*(F(283, 1000)*q+F(82, 1000))*1000 < 61
    total = 421+98+163+61
    assert 260+(total+720+680)*H < 270
    assert F(11, 400)*H/4 < F(2, 100000)
    assert 50*(total+F(122, 10)+F(2, 100)) < 38000
    # Return tail. Integrate in reverse order from all g to late f.
    all_out = ratio*F(3, 100)/(1-g*ratio)
    late_0, late_1 = g*g*ratio*all_out, g*q*q/(2*a)
    fixed = 100*cp*4*ratio*late_0
    linear = 100*cp*(4*ratio*late_1+end/a)
    assert fixed < F(1, 80) and linear < F(17, 10)
    return fixed, linear


def data(name, columns):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        return [tuple(map(int, row)) for row in rows]


def check_rows():
    values = data("tests", "N first later margin certified")
    for (n, first, tail, margin, safe), power in zip(values, range(9, 16), strict=True):
        assert n == 2**power
        assert (first-1)*n < 38*SCALE <= first*n
        assert (tail-1)*80*n < (n+136)*SCALE <= tail*80*n
        assert margin*80*n <= (9*n-3176)*SCALE < (margin+1)*80*n
        assert safe == int((9*n-3176)*100 > 80*n)
    return values[0]


def signed_margin(y, s, offset):
    value = abs(s-y*offset)
    if s == 0:
        return F(1, 2)-value
    if s == 1:
        return min(value-F(1, 2), 1-value)
    return value-1


def control_rows():
    pairs = [(0, 1), (1, 64), (1, 32), (4, 127), (1, 24), (3, 64), (1, 16)]
    keys = product(pairs, (1, 2, 3, 4, 8, 16, 0))
    values = data("controls", "numerator denominator k gain margin low high")
    for row, ((a, b), count) in zip(values, keys, strict=True):
        assert row[:3] == (a, b, count)
        _, _, _, offset, margin, low, high = row
        g = F(a, b)
        exact = sum((-1)**(j+1)*g**j for j in range(1, count+1)) if count else F(a, a+b)
        assert 0 <= exact <= F(1, 16)
        gap = abs(offset-SCALE*exact)
        assert 2*gap < 1 or (2*gap == 1 and offset % 2 == 0)
        worst = min(signed_margin(y, s, exact) for y, s in product((4, 12), (-1, 0, 1)))
        assert margin <= SCALE*worst < margin+1
        assert low == int(100*worst > 1) and high == int(1000*worst > 123)
    return len(values)


def challenges():
    # The split that maximizes worst margin lies at the unique crossing.
    left, right = F(31498, 10**6), F(31499, 10**6)
    equalizer = lambda g: 4*g*(1-g)+12*g-F(1, 2)
    assert equalizer(left) < 0 < equalizer(right)
    assert F(122, 1000) < 4*left*(1-left) < 4*right*(1-right) < F(123, 1000)
    g = F(1, 32)
    first = 1+4*g-F(123, 1000)
    second = first-4*g*g
    assert first > 1 > second > F(1, 2)
    return first, second


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    tail = proof()
    bounds = check_rows()
    count = control_rows()
    scores = challenges()
    if args.details:
        print("Smallest N", bounds, "late coefficients", *map(float, tail))
        print("Perturbed limiting scores", *map(float, scores))
    print("645 verified 7 bound rows and", count, "gain limits")
