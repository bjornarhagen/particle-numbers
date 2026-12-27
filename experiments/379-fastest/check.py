"""Rebuild study 379 by grid identities, bisection and cosine enclosures."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
LIMIT = 10**12
FOUR_C = F(62, 25)


def read(name, fields, count):
    with (BASE/name).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == fields.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == count and all(len(row) == len(fields.split()) for row in rows)
    return rows


def grid():
    values = range(1, 6)
    for a, b, c, r, p, x in product(values, repeat=6):
        t = b-x
        n = (b-a)*(c-b)
        # Use 2B times w and 2B times (Q.P)², replacing 2B p² by AC.
        w = n+t*b*(2*r*r*x-4*r*p+1)
        radial = t*(a*c+2*b*r*x*(r*x-2*p))
        tangent = (x-a)*(c-x)*b
        assert x*w-radial == tangent
        # Remove the common (rho-1+y) w term from U22 w.
        assert 2*x*w-2*radial == 2*tangent
        # Differentiate the two terms of I in t and reverse the sign.
        assert -(r*b-p)+r*t == p-r*x
        assert n*p-n*(p-r*b) == r*b*n

    # Compare coefficients in the order a², aa', ab, ab', a'², a'b, b², b'².
    for h, d, e, s, ds, v in product(values, repeat=6):
        kinetic = (d*d+s*s*h*h, 2*h*d, -2*d*s, 2*h*s, h*h, -2*h*s, s*s, 1)
        shifted = ((e-h*s*s)*h, 0, 4*d*s+2*h*ds, 0, 0, 0, v, 0)
        total = (d*d+h*e, 2*h*d, 2*(d*s+h*ds), 2*h*s, 0, 2*h*s, 0, 0)
        coeffs = tuple(k+u-z for k, u, z in zip(kinetic, shifted, total, strict=True))
        assert coeffs == (0, 0, 0, 0, h*h, -4*s*h, 4*s*s+v-3*s*s, 1)
    for x, z, c in product(values, repeat=3):
        assert (1-c)*((x-z)**2-c*x*x)+c*z*z == (x-c*x-z)**2


def radical(x, up):
    assert x > 0
    unit = 10**30
    z = x*unit**2
    lo, hi = 0, 2*unit
    while hi**2 <= z:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**2 <= z:
            lo = mid
        else:
            hi = mid
    return F(hi if up and lo**2 < z else lo, unit)


def verify_criteria():
    fields = "a_lo9 a_hi9 b_lo9 b_hi9 c_lo9 c_hi9 p_lo9 p_hi9 y_lo9 y_hi9 r_lo9 r_hi9"
    row, = read("criteria.csv", fields, 1)
    kl, ku = F(151566170, 2**30), F(151566898, 2**30)
    dl, du = F(1, 10**7), F(1, 10**6)
    al, au = 2*kl**2, 2*ku**2
    bl, bu = 1-au/2-du/2, 1-al/2-dl/2
    cl, cu = 1-au/2+dl/2, 1-al/2+du/2
    pl, pu = kl*radical(cl/bu, False), ku*radical(cu/bl, True)
    hl, hu = (al+cl)/2, (au+cu)/2
    yl = radical(al**2+cl**2-au*cu, False)-hu
    yu = radical(au**2+cu**2-al*cl, True)-hl
    rl, ru = 3*pl/(3*hu+yu), 3*pu/(3*hl+yl)
    vals = (al, au, bl, bu, cl, cu, pl, pu, yl, yu, rl, ru)
    for i, (bound, x) in enumerate(zip(row, vals, strict=True)):
        assert 0 <= (bound-x*10**9)*(1 if i % 2 else -1) < 1
    bounds = [F(v, 10**9) for v in row]
    assert all(0 < x < y for x, y in zip(bounds[::2], bounds[1::2], strict=True))
    assert dl > 0 and bounds[1] < bounds[2]
    a = F(398, 10000)
    b = (F(98, 100), F(981, 1000))
    p = (F(141, 1000), F(1413, 10000))
    r = (F(213, 1000), F(214, 1000))
    assert a < bounds[0] and F(45, 100) < bounds[8]
    for pos, (low, high) in ((2, b), (6, p), (10, r)):
        assert low < bounds[pos] < bounds[pos+1] < high
    for radius, root, factor, current, t in product((a, b[1]), b, r, p, (0, 1)):
        assert 500-2000*factor*current > 439
        assert abs(current-factor*radius)*1000 < 133
        assert factor*root*100 < 21
        assert abs(factor*root-current-factor*t/2)*100 < 7
    assert 133**2 < 41*439 and 70*100 < 21*439
    assert 20000*a+10000*b[0]-10000+4500-820-3*21**2 > 2950
    assert 4*21**2*62 < (2950-50)*38 and 2480 < 625*5


@lru_cache(None)
def pi_pair(bits):
    # Use an even number of terms, ending with a lower sum.
    count = bits//2+8
    assert count % 2 == 0

    def term(n):
        k = 2*n+1
        return 4*(F(1, k*2**k)+F(1, k*3**k))

    lower = sum(term(i)-term(i+1) for i in range(0, count, 2))
    scale = 2**bits
    lo = F(floor(scale*lower), scale)
    hi = F(ceil(scale*(lower+term(count))), scale)
    assert 0 < hi-lo < F(1, 2**128)
    assert 64*lo**2 > 625 and hi < F(22, 7) and hi**2 < 4*FOUR_C
    return lo, hi


def cosine(x, bits):
    assert 0 < x < F(22, 7)
    result = term = F(1)
    for i in range(2, 256, 2):
        term = -term*x*x/(i*(i-1))
        if i >= 4 and abs(term)*2**bits < 1:
            return min(result, result+term), max(result, result+term)
        result += term
    raise ArithmeticError("cosine")


def lower(angle, pi, bits):
    if angle in (1, F(1, 2), F(1, 3)):
        cosine_value = {1: -1, F(1, 2): 0, F(1, 3): F(1, 2)}[angle]
        value = FOUR_C*(1-cosine_value)/2
        return value, value
    assert 0 < angle*pi[1] < pi[0]
    hi = cosine(angle*pi[0], bits)[1]
    lo = cosine(angle*pi[1], bits)[0]
    assert 0 < hi-lo < F(1, 2**128)
    return FOUR_C*(1-hi)/2, FOUR_C*(1-lo)/2


def compare(row, bits):
    m, first, count, order, jl, ju, rl, ru = row
    pi = pi_pair(bits)
    angle = F(2-m%2, m)
    candidates = {(m-1)//2, (m-(m-1)//2) % m}
    assert first == min(candidates) and len(candidates) == count
    assert all(abs(2*j-m) == angle*m for j in candidates)
    assert order == next(k for k in range(1, m+1) if first*k % m == 0)
    assert 0 < jl < ju and 0 < rl <= ru and (rl < ru) == (m > 2)
    low = lower(angle, pi, bits)
    high = tuple((angle*p)**2 for p in pi)
    if m >= 3:
        second = angle+F(2, m)
        if high[1] >= FOUR_C or high[1] >= lower(second, pi, bits)[0]:
            return False
        ratios = ((low[0]/pi[1]**2, low[1]/pi[0]**2),
                  (high[0]/FOUR_C, high[1]/FOUR_C))
    else:
        assert first == 0 and angle == 1
        ratios = ((1, 1), (1, 1))
    for i, (x, pair) in enumerate(zip(row[4:], (low, high, *ratios), strict=True)):
        left, right = (v*LIMIT for v in pair)
        if i % 2 == 0:
            if not x <= left <= right < x+1:
                return False
        elif not x-1 < left <= right <= x:
            return False
    return True


def verify_gaps(details):
    header = "m first count order j_lo12 j_hi12 ratio_lo12 ratio_hi12"
    rows = read("gaps.csv", header, 128)
    misses = []
    for m, row in enumerate(rows, 1):
        assert row[0] == m
        assert any(compare(row, bits) for bits in (160, 224, 320, 512)), row
        _, first, count, order, jl, ju, rl, ru = row
        if 2*first != m-(2 if m % 2 == 0 else 1) or count != 1+int(m >= 3):
            misses.append(("winning parts", m))
        if order*(1+int(m % 4 == 2)) != m:
            misses.append(("repeat length", m))
        if m % 2 == 0:
            earlier = rows[m//2-1]
            if m % 4:
                assert earlier[4:] == row[4:]
            else:
                assert earlier[4] > ju
        if m > 2 and ru >= 8*rl:
            misses.append(("gap bounds", m))
        if details:
            print("cells", m, "index", first, "order", order,
                  "gap relative to two cells", F(rl, LIMIT), F(ru, LIMIT))
    for parity, expected in ((1, 21), (0, 40)):
        below = [m for m, *_, v in rows if m % 2 == parity and F(v, LIMIT) < F(1, 100)]
        if below != list(range(expected, 129, 2)):
            misses.append(("threshold", parity, below))
    return misses


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    grid()
    verify_criteria()
    misses = verify_gaps(args.details)
    print("379 checked the form, one criteria row and 128 gap comparisons.")
    print("misses", misses)


if __name__ == "__main__":
    main()
