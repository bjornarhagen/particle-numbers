"""Independent half-lap audit by bisection of the residual center times."""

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
    assert 0 <= y[0] <= y[1] <= 14*SCALE
    val = term = frac(1)
    for j in range(1, 146 if y[1] > 4*SCALE else 92):
        term = times(term, y, frac(1, j))
        val = plus(val, term)
    # Tail bounded by another copy of the last term.
    return val[0], val[1]+term[1]


def decay(y):
    return divide(frac(1), exponential(y))


def sinc(v):
    assert max(map(abs, v)) < SCALE//10**6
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
        rhs = times(frac(3*d, 10), base, sinc(times(frac(6, 5*n), base)))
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
    c = [3, Q(17, 32), Q(3, 16), Q(3, 32)]
    p = [1]+[Q(1, 4)]*4
    P = [4, 2, 1, 1]
    A = [Q(1, 2**r) for r in range(5)]
    assert 18*SCALE < 1000*decay(frac(4))[0] < 1000*decay(frac(4))[1] < 20*SCALE
    assert Q(13, 4)-Q(3*98, 400) < Q(26, 10)
    assert (Q(26, 10)**2-1)/2+Q(5, 32) < 4
    P2 = product(c, c, 4)
    for r in range(1, 4):
        assert P2[r]/2+3*A[r]/16 < P[r]
    cube = product(product(A, p, 5), product(p, p, 5), 5)
    for r, bound in enumerate([1, 2, 3, 5, 11]):
        assert cube[r] <= bound
    first = product(p, c, 4)
    pp, dp, cp = product(p, P, 4), product(p[1:], c, 4), product(c, cube, 4)
    for r in range(4):
        assert first[r] <= (3, 2, 2, 2)[r]
        assert pp[r]+dp[r]+cube[r]/32 <= (5, 4, 5, 6)[r]
        assert 3*cp[r]+cube[r+1] <= 32*(1, 1, 2, 3)[r]
    k = Q(40000000)
    assert 9+2/k < Q(91, 10) and 5+Q(91, 10)/k < Q(51, 10)
    a, b = Q(51, 10), Q(91, 10)
    assert Q(92, 16)*b+Q(15, 4)*a*a+a**3/k+46+10/k < 200
    assert 15+3/k < 16 and 1+a/k < Q(17, 16)
    assert 3*Q(81, 64)-Q(17, 16) < 3
    assert 1+128+200*(1+Q(63, 2)) == 6629
    assert exponential(frac(14))[1]+SCALE < 2000000*SCALE
    assert 6629*10**6 < 7*10**9 < k**3/16
    assert Q(9, 4)*(7*10**9+1)+31 < 2*10**10


def inside(x, left, right, denominator):
    return left*SCALE < x[0]*denominator <= x[1]*denominator < right*SCALE


def peak_bounds(T, F, kap):
    assert inside(T, 7852, 7856, 1000) and inside(F, 1970, 1971, 10**5)
    assert inside(kap, 149, 152, 1000)
    k = Q(4*10**7)
    n = 10**8
    assert 2*10**10 == 500*k
    assert Q(7856, 1000)+5/(k-1) < 8
    assert (3+513/k)/k+Q(4, 100*n) < Q(1, 10**6)
    assert exponential(frac(1, 39999999))[1]*10**6 < SCALE*1000001
    assert 9999*10**6 > 4001*1000001
    assert 2/Q(22, 7)**2 > Q(1, 5)
    assert 500+Q(21, 16)+18+Q(3, 4) < 530
    assert k < 2*k-3 and 530+Q(10201, 8000) < 532
    assert (Q(1963, 1000)-Q(3340, n))*Q(197, 10000) > Q(386, 10000)
    assert 532*Q(25, 4)+8+Q(5, 2) < 3340 and Q(1971*1964, 10**8) < Q(4, 100)
    assert 530+101+509 < 2000
    assert 100*k/(k-1) < 101 < 26*4
    assert Q(100**3, 6)+15000+Q(17, 32)*101 < 182000 and 206*182000 < k
    assert 13200+101 < 14000
    assert 500+103**2+2+151/k < 11500
    assert 51*(1-51/k**2) > Q(101, 2)
    assert 13+51**2/k < 14
    assert 1+1+151+14+1 < 10**8 and 51*11500 < k
    assert 201*10**8 < Q(149, 1000)*4*10**11
    assert Q(25, 4)*Q(20225, 100000)+Q(8, 6*n) < Q(1963, 1000)**2/2
    assert Q(532*25, 4*n) < Q(1, 1000)


def down(x):
    a, b = (z*10**9//SCALE for z in x)
    assert a == b
    return a


def case(n, d, ell, T, F):
    delta = wrapped(n, d, ell, T)
    tau = times(frac(1, 2*n), plus(times(frac(ell), T), times(frac(1, n), delta)))
    if ell == 0:
        level = frac(0)
    else:
        ratio = decay(tau) if ell > 0 else exponential(minus(tau))
        level = times(frac(n), F, plus(ratio, frac(-1)))
    factor = decay(times(frac(1, 4*(n+ell)), T))
    diff = plus(level, times(frac(n), F, plus(frac(1), minus(factor))))
    left = (115, 38, -39)[ell+1]
    good = inside(diff, left, left+(2 if ell == -1 else 1), 1000)
    if d*ell:
        good &= inside(times(frac(d*ell), delta), 235, 236, 100)
    else:
        good &= delta == frac(0)
    if ell:
        good &= inside(times(frac(-ell), level), 77, 78, 1000)
    else:
        good &= level == frac(0)
    return down(delta), down(level), diff, good


def decision(value, error):
    if value[0] > error[1]:
        return 1
    if value[1] < -error[1]:
        return -1
    assert max(map(abs, value)) <= error[0]
    return 0


def boundaries(n, T, F, kap):
    correction = frac(3325, n*n)
    z = times(frac(1, 4*n), T)
    loss = plus(frac(1), minus(decay(z)))
    lo = times(frac(n), F, plus(loss, minus(correction)))
    later = decay(times(frac(4, 8*n+5), T))
    target = decay(times(frac(1, 4*n+4), T))
    hi = times(frac(n), F, plus(target, minus(times(later, plus(frac(1), correction)))))
    center = times(frac(25, 4), kap)
    bare = times(F, center)
    edge = times(F, plus(center, times(frac(n*n), plus(loss, minus(z)))))
    error = times(F, frac(125*201*10**8, 8*n))
    bits = ((100*n-1)//3).bit_length()
    ok = all(inside(x, 386, 388, 10000) for x in (lo, hi))
    ok &= inside(bare, 18, 19, 1000) and inside(edge, -20, -19, 1000)
    return (n, bits, down(lo), down(hi), down(bare), down(edge),
            decision(bare, error), decision(edge, error)), ok


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n d10 b l offset level gap stop", 135)
    controls = table("controls.csv", "n bits low high bare edge s0 s1", 5)
    T = times(frac(10), plus(arc(2), arc(3)))
    F = decay(times(T, frac(1, 2)))
    kap = plus(frac(25, 16), times(frac(11, 16), plus(frac(1), minus(F))),
               times(frac(-17, 64), T))
    check_coefficients()
    peak_bounds(T, F, kap)
    misses = []
    for n, bits in [(10**8, 32), (102334155, 32), (10**12, 45), (10**14, 52), (10**18, 65)]:
        for d in range(-1, 2):
            cases = [case(n, d, ell, T, F) for ell in (-1, 0, 1)]
            for b in range(-1, 2):
                for ell, (offset, level, diff, ok) in enumerate(cases, -1):
                    gap = plus(diff, frac(29*b, 1000))
                    assert gap[0]*gap[1] > 0
                    stop = int(gap[0] < 0)
                    row = n, d, b, ell, offset, level+29000000*b, down(gap), stop
                    assert row == next(tests)
                    if not ok or stop != int(ell > 0):
                        misses.append(("return", row))
                    if details and n == 10**8:
                        print("485 gate", *row)
        row, ok = boundaries(n, T, F, kap)
        assert row == next(controls)
        if not ok or row[1] != bits or row[-2:] != ((0, 0) if n <= 102334155 else (1, -1)):
            misses.append(("precision", row))
        if details:
            print("485 controls", *row)
    print("485 verified wave, gates and boundaries plus 135+5 rows. Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
