"""525. Conjugate bounds, fixed total differences and exact floor tests."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = 1 << 200
S = isqrt(5*P*P)
R = Q(S, P)
U = Q(S+1, P)


def root(n):
    # floor of cube root of integer n
    left = 0
    for j in reversed(range(n.bit_length()//3+1)):
        trial = left+(1 << j)
        if trial**3 <= n:
            left = trial
    assert left**3 <= n < (left+1)**3
    return left


def cap(r):
    # c*^3 = 243 sqrt(5)/20 - 27
    return Q(root(((243*r/20-27)*P**3)//1), P)


def constants():
    assert Q(".552") < cap(R) < cap(U)+Q(1, P) < Q(".553")
    assert Q(".381") < (3-U)/2 < (3-R)/2 < Q(".382")
    assert Q(".236") < R-2 < U-2 < Q(".237")
    assert Q(".263") < Q(5, 2)-U < Q(5, 2)-R < Q(".264")
    assert Q("19.98")*2000 > 34**3
    assert Q(".552")*34-3-Q(240, 34) > 8
    assert 2*Q(".553") < Q(".001")*34**2
    assert Q(".999")*Q("19.98") > Q("19.90")
    assert Q("1.001")*Q("28.32") < Q("28.44")
    assert Q("2.45") < 71/Q("28.32") and 142*Q("1.001") < 150
    assert 150+4*Q(".553")*34+4*(34*Q(".553"))**2 < Q(".38")*34**3
    h = 34*Q(".65")
    assert (U*h+Q(".38"))*(150+(1+34*Q(".553"))*h) < 34**3
    assert 150+Q(".38")**2 < 240*Q(".65")
    assert Q(".38")*Q(".237")+Q(".38")/(5*Q(".65")**3) < 2
    assert Q(".44")*U < 1-Q(1, 1000**2) and Q(".45")*R > 1
    assert (Q(".263")-Q(1, 1000**2))*Q(".44")+Q(".236")-Q(".001") > Q(".34")
    assert 1-Q(".381")+Q(1, 1000**2) < Q(".68")
    assert 4**5*Q(".553")**3 < 9**3
    assert Q(".001")*(Q("1.001")**2+1) < Q(".39")


def split(m):
    q = (3*m-isqrt(5*m*m)-1)//2
    # x²-3x+1 vanishes exactly at the two conjugates.
    assert q*(3*m-q) < m*m < (q+1)*(3*m-q-1)
    return q


def closest(m, q, K):
    # h=0 costs at least m-2K. For h>0 test both neighbors
    # of h*q/m. Other u differ by more than one.
    best = m-2*K
    for h in range(1, 4*K+1):
        for u in (h*q//m, h*q//m+1):
            v = h-u
            if max(abs(u), abs(v)) > 2*K:
                continue
            values = []
            for e in (-K, K-u):
                for f in (-K, K-v):
                    values.append((q+e+u)*(m+e+f)-(q+e)*(m+e+f+h))
            assert min(values) > 0 or max(values) < 0
            best = min(best, *map(abs, values))
    assert 150 < best < m-4*K*K
    return best


def tests():
    for m in (39600, 40000, 10**5, 10**6, 10**9):
        q = split(m)
        lo = Q(root(m*P**3), P)
        hi = lo+Q(1, P)
        K = (lo*cap(R)-3-240/lo)//1
        assert hi*(cap(U)+Q(1, P))-3-240/hi < K+1
        yield m, q, K, closest(m, q, K)


def even_factor(m, w):
    lo, hi = 0, m
    while lo+1 < hi:
        mid = (lo+hi)//2
        rem = m*m-320*w*mid
        if rem >= 0 and rem*rem >= m**3:
            lo = mid
        else:
            hi = mid
    return 2*lo


def controls():
    fib = [0, 1]
    while len(fib) <= 28:
        fib.append(sum(fib[-2:]))
    for j in range(18, 29, 2):
        h, u, v = fib[j], fib[j-2], fib[j-1]
        assert u+v == h and h >= 1000
        assert Q(".44") < h*((3-U)*h/2-u) < h*((3-R)*h/2-u) < Q(".45")
        d0 = (5*h*h-isqrt(20*h**4)-1)//2
        assert d0 < (Q(5, 2)-U)*h*h < (Q(5, 2)-R)*h*h < d0+1
        # The second trial advances the fractional part by
        # h(alpha*h-u) modulo one. Choose it exactly when no wrap.
        d = d0+h if split((d0+h)*h+v) == split(d0*h+v)+h*u else d0
        m = d*h+v
        q = split(m)
        change = q-d*u
        assert change*2 > v > u
        assert change**3 < m*cap(R)**3
        assert 10**6 <= m and h*h < m and d == m//h
        W = (d+1)*h
        J = even_factor(m, W)
        n0, n1 = J*(W-h), J*W
        assert n0 % 2 == n1 % 2 == 0 and 10**7 <= n0 < n1
        assert m*m < Q(402*2, 5)*n0 and 160*n1 < m*m
        scale = 10**12
        frac = split(m*scale)-scale*q
        assert 39*scale < 100*frac < 100*scale
        ratio = 1+root(((change*scale)**3-1)//m)
        yield j, h, u, d, m, q, change, n0, n1, frac, ratio


def verify(name, fields, expected, count, details):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        actual = [tuple(map(int, row)) for row in reader]
    assert len(actual) == len(expected) == count
    for row, calc in zip(actual, expected):
        assert row == calc, (row, calc)
        if details:
            print(name, *row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    constants()
    verify("tests.csv", "m q K minimum", list(tests()), 5, args.details)
    verify("controls.csv", "j h u d m q change n0 n1 frac ratio", list(controls()), 6, args.details)
    print("525 verified five determinant minima and six Fibonacci ratios")
