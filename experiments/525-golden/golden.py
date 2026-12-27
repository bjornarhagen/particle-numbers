"""525. Exact determinant minima and Fibonacci ratios."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = 10**60
ROOT = Q(isqrt(5*S*S), S)
ALPHA = (3-ROOT)/2
MU = ROOT-2
RHO = Q(5, 2)-ROOT
ERR = Q(1, 10**30)


def cube_root(x):
    target = x*S**3
    left, right = 0, S
    while right**3 <= target:
        right *= 2
    while left+1 < right:
        mid = (left+right)//2
        if mid**3 <= target:
            left = mid
        else:
            right = mid
    return Q(left, S)


LIMIT = 3*MU/(2*cube_root(RHO))


def floor_value(x, scale=1):
    v = ((x-ERR)*scale)//1
    assert v == ((x+ERR)*scale)//1
    return v


def analytic():
    assert Q(".381") < ALPHA-ERR < ALPHA+ERR < Q(".382")
    assert Q(".236") < MU-ERR < MU+ERR < Q(".237")
    assert Q(".263") < RHO-ERR < RHO+ERR < Q(".264")
    assert Q(".552") < LIMIT-ERR < LIMIT+ERR < Q(".553")
    # Transfer the wait, interpolation, and spacing estimates from 522.
    z = Q(1, 34)
    bound = Q(".553")
    assert 34**3 < 39600 < Q("19.98")*2000
    assert 2*bound*z*z < Q(".001")
    assert Q("19.98")*Q(".999") > Q("19.90")
    assert Q("28.32")*Q("1.001") < Q("28.44")
    assert Q("28.32")*Q("2.45") < 71
    assert 142*Q("1.001") < 150
    assert 8 < Q(".552")/z-3-240*z
    # Any determinant at most 150 forces h>.65M and a larger budget.
    l = Q(".65")
    d = Q(".38")
    assert 150*z**3+4*bound*z*z+4*bound**2*z < d
    assert (150*z*z+(bound+z)*l)*(Q("2.237")*l+d*z) < 1
    assert 1+Q(".237")*d+d/(5*l**3) < 3
    assert (150+d*d)/l < 240
    # The even Fibonacci subsequence. y bounds 1/h.
    y = Q(".001")
    assert Q(".44") < (1-y*y)/(ROOT+ERR) < 1/(ROOT-ERR) < Q(".45")
    assert Q(".263")-y*y > Q(".26") and Q(".264")+y+y*y < Q(".27")
    assert (Q(".236")+(Q(".263")-y*y)*Q(".44")-y) > Q(".34")
    assert 2*Q(".34") > 1-Q(".381")+y*y
    # Second derivative of c* z^(1/3) has magnitude below two.
    assert (bound/9)**3 < Q(1, 4)**5
    assert (y+y*y)**2+y*y < Q(".39")*y
    assert Q(".26")*1000**3 > 10**6


def minimum(m, q, K):
    # Center the two errors on their midpoint. Fixed differences
    # (u,v) give extrema at opposite corners of the allowed rectangle.
    best = m
    for u in range(2*K+1):
        for v in range(1 if u == 0 else -2*K, 2*K+1):
            center = m*u-(u+v)*q
            radius = (u+abs(v))*K-u*abs(v)
            best = min(best, abs(center)-radius)
    assert best > 0  # closest corner is then an attained minimum
    return best


def tests():
    for m in (39600, 40000, 10**5, 10**6, 10**9):
        q = floor_value(m*ALPHA)
        M = cube_root(m)
        K = floor_value(LIMIT*M-3-240/M)
        yield (m, q, K, minimum(m, q, K))


def controls():
    u, v, h = 1, 1, 2
    for j in range(3, 29):
        if h >= 1000 and j % 2 == 0:
            assert Q(".44") < (ALPHA*h-u)*h < Q(".45")
            d0 = floor_value(RHO*h*h)
            trials = []
            for d in (d0, d0+h):
                m = d*h+v
                q = floor_value(ALPHA*m)
                trials.append((ALPHA*m-q, d, m, q))
            assert abs(trials[0][0]-trials[1][0]) > ERR
            frac, d, m, q = max(trials)
            assert frac-ERR > Q(".39")
            change = max(abs(a*b-c) for a in (d, d+1)
                         for b, c in ((u, q), (v, m-q)))
            assert change == q-d*u
            ratio = change/cube_root(m)
            assert ratio+ERR < LIMIT
            assert 10**6 <= m < 10**17 and 0 < u < h <= isqrt(m)
            assert m//h == d
            W = (d+1)*h
            # Largest even J with 160 W J <= m^2-m sqrt(m).
            high = 1+isqrt(m**3-1)
            J = 2*((m*m-high)//(320*W))
            counts = [J*(d+i)*h for i in (0, 1)]
            assert 10**7 < counts[0] < counts[1]
            yield (j, h, u, d, m, q, change, *counts,
                   floor_value(frac, 10**12), -floor_value(-ratio, 10**12))
        u, v, h = v, h, h+v


def write(name, labels, data):
    with (HERE/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    analytic()
    write("tests.csv", "m q K minimum", list(tests()))
    write("controls.csv", "j h u d m q change n0 n1 frac ratio", list(controls()))
