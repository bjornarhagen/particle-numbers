"""Independent full-lap audit by bisection of the residual center times."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**302


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def square(x):
    return times(x, x)


def arc(q):
    y = frac(0)
    for j in range(156):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def divide(a, b):
    assert b[0] > 0
    return times(a, (SCALE**2//b[1], -(-SCALE**2//b[0])))


def exponential(y):
    assert 0 <= y[0] <= y[1] <= 20*SCALE
    val = term = frac(1)
    for j in range(1, 146 if y[1] > 4*SCALE else 92):
        term = times(term, y, frac(1, j))
        val = plus(val, term)
    # Tail bounded by another copy of the last term.
    return val[0], val[1]+term[1]


def decay(y):
    return divide(frac(1), exponential(y))


def sinc(v):
    assert max(map(abs, v)) < SCALE//10**5
    z = minus(square(v))
    term = val = frac(1)
    for i in range(1, 9):
        term = times(term, z, frac(1, 2*i*(2*i+1)))
        old, val = val, plus(val, term)
    return old[0], val[1]


def wrapped(n, d, ell, T):
    if d*ell == 0:
        return frac(0)
    # u = n^2 (t_j - j*pi/k). Residual increases on the whole bracket.
    lo, hi = -4*SCALE, 4*SCALE
    for _ in range(100):
        u = (lo+hi)//2
        base = plus(times(frac(ell), T), times((u, u), frac(1, n)))
        rhs = times(frac(-3*d, 10), base, sinc(times(frac(6, 5*n), base)))
        assert -4*SCALE < rhs[0] <= rhs[1] < 4*SCALE
        if rhs[0] > u:
            lo = u
        else:
            assert rhs[1] < u
            hi = u
    return lo, hi


def product(a, b, m):
    return [sum(Q(a[j], factorial(j))*Q(b[r-j], factorial(r-j))
                for j in range(r+1))*factorial(r) for r in range(m)]


def check_coefficients():
    c = [7, Q(17, 32), Q(3, 16), Q(3, 32)]
    p = [1]+[Q(1, 4)]*4
    P = [25, 4, 2, 1]
    A = [Q(1, 2**r) for r in range(5)]
    assert decay(frac(8))[1]*1000 < SCALE
    assert Q(15, 2)-Q(3*999, 4000) < 7
    assert Q(48, 2)+Q(5, 32) < 25
    P2 = product(c, c, 4)
    for r in range(1, 4):
        assert P2[r]/2+3*A[r]/16 < P[r]
    cube = product(product(A, p, 5), product(p, p, 5), 5)
    for r, bound in enumerate([1, 2, 3, 5, 11]):
        assert cube[r] <= bound
    first = product(p, c, 4)
    pp, dp, cp = product(p, P, 4), product(p[1:], c, 4), product(c, cube, 4)
    for r in range(4):
        assert first[r] <= (7, 3, 3, 3)[r]
        assert pp[r]+dp[r]+cube[r]/32 <= (27, 13, 13, 15)[r]
        assert 3*cp[r]+cube[r+1] <= 32*(1, 2, 3, 5)[r]
    k = Q(4*10**15)
    assert 40+3/k < Q(401, 10) and 10+Q(401, 10)/k < Q(101, 10)
    a, b = Q(101, 10), Q(401, 10)
    assert Q(92, 16)*b+Q(15, 4)*a*a+a**3/k+96+16/k < 720
    assert 35+5/k < 36 and 1+a/k < Q(101, 100)
    assert 1+576+720*(1+Q(255, 2)) == 93097
    assert Q(93097*486*10**9, 214) < 22*10**13
    assert Q(101, 50)*(22*10**13+1)+379 < 5*10**14
    assert Q(1, 8)+49 < 50 and Q(21, 16)+98+2+Q(1, 8) < 150
    assert 2/Q(22, 7)**2 > Q(1, 5) and 150-2000+101 < -50
    assert 100*k/(k-1) < 101 < 26*4
    assert Q(100**3, 6)+35000+Q(17, 32)*101 < 202000 and 214*202000 < k
    assert 13200+101 < 14000 and 107**2+3+351/k < 12000
    assert 51*(1-51/k**2) > Q(101, 2) and 13+51**2/k < 14
    assert 1+1+351+14+1 < 10**13 and 51*12000 < k
    assert 51*10**13/k < Q(192, 100)


def inside(x, left, right, denominator):
    return left*SCALE < x[0]*denominator <= x[1]*denominator < right*SCALE


def verify(T):
    assert inside(T, 7853, 7855, 1000)
    C = Q(17, 16)
    k = Q(4*10**5)
    m, w = Q(101, 100), Q(27, 100)
    assert 3*m**2-C < 2 <= C+Q(94, 100) and C*m < Q(108, 100)
    assert decay(frac(3, 8))[1]*1000 < SCALE*688
    assert 3*m*m*688 < 2000*C
    assert 2+6*m*w*w < Q(5, 2) and 18*m*w+6*w**3 < 6
    assert 24*m*w < 7 and 18*m+36*w*w < 21
    assert exponential(frac(1))[0]*3 > SCALE*8
    assert C*16/25+Q(30*94*3, 8*10**4) < Q(786, 1000)
    assert exponential(frac(20))[1] < 486*10**6*SCALE
    force3, force4 = Q(652, 100), Q(2282, 100)
    assert Q(1, 4)+Q(786, 10)+(force4+700/k)*16/25 < 100
    assert Q(17, 4)+16*force3+128*force4 < k/100
    assert (160+448)/k+Q(786, 10) < 100
    assert Q(17, 4)+40+128*force3+128*486*10**6/k < 3*k/4
    assert 5+Q(16*108+128*54, 100) < 92 < k/100
    assert Q(17, 4)+16*Q(54, 100)+320 < 333 < k/50
    assert 125+16*108 < 1900
    assert k*150+158+16*(108*k+54) < 1900*k
    assert 2*92+38*m+m**2/2 < 224
    assert 184+38*m+76+2*m+(722+38*m+m*m/4)/k < 302
    assert 302 < 7*k/10 and Q(49, 100) < Q(1, 2)
    assert Q(1571, 100)+10/(k-1) < 16
    assert 666+138*m < 810
    assert C/2 < Q(54, 100) and Q(3, 16)+C/4 < Q(1, 2)
    assert 6*Q(908, 100) < 14*4
    assert 16*184+128*810+Q(17, 4)+8+112+14 < 107000
    assert (m+1+7/k)*107000 < 216000
    assert k < 2*(k-2) and 2*m*m+14 < 17
    assert 216000+49+Q(289, 4) < 220000
    assert Q(7853, 1000)*k > Q(157, 100)*5*(k+Q(1, 4))
    assert Q(157, 100)-Q(55, 100)-2/k > Q(4, 5)
    assert Q(7855, 1000)+Q(3*8, 10**7) < 8
    check_coefficients()


def down(x):
    a, b = [v*10**9//SCALE for v in x]
    assert a == b
    return a


def certificate(n, d, ell, T):
    delta = wrapped(n, d, ell, T)
    if ell:
        z = plus(times(frac(ell, 2*n), T), times(delta, frac(1, 2*n*n)))
        ratio = decay(z) if ell > 0 else exponential(minus(z))
        scaled = times(frac(n), ratio)
        middle = plus(scaled, frac(-n))
        err = times(scaled, frac(1375000, n*n))
        lo, hi = plus(middle, minus(err)), plus(middle, err)
        centers = [down(delta), down(middle), down(lo), -down(minus(hi))]
        good = inside(times(frac(-ell), middle), 3926, 3928, 1000)
    else:
        lo = frac(-1375000, n)
        hi = minus(lo)
        ticks = (1375000*10**9+n-1)//n
        centers = [0, 0, -ticks, ticks]
        good = True
    if d*ell:
        good &= inside(times(frac(-d*ell), delta), 235, 236, 100)
    else:
        good &= delta == frac(0)
    signs = []
    for t in [-2*SCALE, 0, 2*SCALE]:
        if t < lo[0]:
            signs.append(1)
        elif t > hi[1]:
            signs.append(-1)
        else:
            assert lo[1] < t < hi[0]
            signs.append(0)
    good &= signs == ([1, 0, -1] if ell == 0 else [-ell]*3)
    return (n, d, ell, *centers, *signs), good


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n d10 l offset center low high minus exact plus", 54)
    controls = table("controls.csv", "n peak low high fixed lower upper", 3)
    T = times(frac(10), plus(arc(2), arc(3)))
    verify(T)
    M = decay(T)
    c = plus(frac(-7, 4), times(frac(17, 16), T), times(frac(3, 4), M))
    kap = plus(frac(9, 4), times(frac(-17, 32), T), times(frac(-11, 16), M))
    fixed = plus(frac(21, 16), times(frac(-5, 16), M), minus(square(c)))
    assert inside(kap, -193, -192, 100)
    misses = []
    for n in (1000000, 1346269, 102334155, 10**12, 10**16, 10**18):
        for d in range(-1, 2):
            for ell in range(-1, 2):
                row, ok = certificate(n, d, ell, T)
                assert next(tests) == row
                if not ok:
                    misses.append(("gate", row))
                if details and n in (10**6, 10**18):
                    print("490 return", *row)
    for power in range(16, 19):
        n = 10**power
        cells = [n]
        for value, radius, limits in [(kap, 51, (-21, -17)), (fixed, 50, (-430, -410))]:
            width = frac(5*radius*10**13, 2*n)
            low, high = plus(value, minus(width)), plus(value, width)
            cells.extend([down(value), down(low), -down(minus(high))])
            if not inside((low[0], high[1]), *limits, 10):
                misses.append(("refinement", n, radius))
        assert tuple(cells) == next(controls)
        if details:
            print("490 refinement", *cells)
    print("490 verified wave and peak bounds, 54+3 rows. Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
