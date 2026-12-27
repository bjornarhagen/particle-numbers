"""Enclose the single-dip threshold and an explicit path by rational arithmetic."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 1 << 196
GRID = 1 << 30
BILLION = 10**9
EPS = F(1, 10**6)


def sqrt(x):
    t = isqrt(floor(x*S*S))
    return F(t, S), F(t+1, S)


def atan(x):
    # Used on [0,1/4]. First omitted power after 52 terms is 105.
    assert 0 <= x <= F(1, 4)
    result = F(0)
    for i in reversed(range(52)):
        result = F(1, 2*i+1) - result*x*x
    lo = x*result
    hi = lo + x**105/105
    return F(floor(lo*S), S), F(ceil(hi*S), S)


def pi():
    a, b = atan(F(1, 5))
    c, d = atan(F(1, 239))
    return 16*a-4*d, 16*b-4*c


P, Q = pi()
R, T = sqrt(2)


def sign(n, target):
    k = F(n, GRID)
    x, y = sqrt(2*k*k/(1-3*k*k))
    lo = (8*k-1)*P - 2*atan(y)[1]
    hi = (8*k-1)*Q - 2*atan(x)[0]
    if hi < target:
        return -1
    if lo > target:
        return 1
    raise ArithmeticError("ambiguous phase sign")


def threshold(r):
    target = r*EPS
    i, j = GRID//8, floor(GRID*F(154, 1000))
    assert sign(i, target) < 0 < sign(j, target)
    while i+1 < j:
        m = (i+j)//2
        if sign(m, target) < 0:
            i = m
        else:
            j = m
    if r < 0:
        k, p, root, error, out = F(i, GRID), P, R, -15*EPS, floor
        d = sqrt(1-3*k*k)[0]
    else:
        k, p, root, error, out = F(j, GRID), Q, T, 7*EPS, ceil
        d = sqrt(1-3*k*k)[1]
    a = root*k
    e = 2*p*(2*k**2-k**4) + 2*root*d/3 + error
    return r, i, j, out(BILLION*a), out(BILLION*e)


def primitive(x):
    return x-x**3/3


def angular(t, m=1):
    if not t:
        return F(0), F(0)
    lower = 2*P**2/(8*Q+2*T*(1/t-1))
    # The last upper endpoint t=1 reverses the sqrt(2) inequality.
    c = 1/t-1-EPS
    upper = 2*Q**2/(8*P+2*(R if c >= 0 else T)*c)
    return m*m*lower, m*m*upper


def path(i):
    t = F(i, 1024)
    radial = R*(primitive(1-EPS)-primitive(t)), T*(F(2, 3)-primitive(t))
    a = radial[0] + angular(t)[0]
    b = radial[1] + angular(t+F(1, 1024))[1]
    return i, floor(a*BILLION), ceil(b*BILLION)


def controls(a, e):
    t = F(1, 10000)
    assert 0 < BILLION*t < a
    assert 15*BILLION**2 > 16*a*a
    assert 2*Q*BILLION*F(31, 256) < e
    assert 2*P*F(7, 16) > F(5, 4)
    for m in (-7, -1, 1, 7):
        x, y = angular(t, m)
        assert x + R*(primitive(1-EPS)-primitive(t)) > F(939, 1000)
        assert BILLION*(y + T*(F(2, 3)-primitive(t))) < e
    # Period and stationary estimates.
    assert 1 - 5/(8*P) > F(4, 5)
    assert R*primitive(F(94, 100))+(2*P*F(89, 100)-2)/8 > F(5, 4)
    assert 2*R*primitive(F(94, 100)) > F(187, 100)
    assert sum(F(7, 10)**j/factorial(j) for j in range(5)) > 2
    assert sum(F(31, 5)**j/factorial(j) for j in range(17)) > 476
    assert 7**8 > 4000005
    assert T*(sqrt(1000)[1]/32 + F(7, 2)/sqrt(F(87, 100))[0]) < 8
    assert 2*T*(F(20, 19)*F(31, 5)+F(25, 24)*F(21, 10)) < 25
    assert sqrt(1+F(1, 959))[1]/(8-T/sqrt(F(96, 100))[0]) < F(154, 1000)


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    bounds = [threshold(-5), threshold(10)]
    costs = [path(i) for i in range(1024)]
    a0, e0 = bounds[0][-2:]
    a1, e1 = bounds[1][-2:]
    controls(a0, e0)
    assert 16*a1*a1 < 15*BILLION**2
    lo = max(row[1] for row in costs)
    hi = max(row[2] for row in costs)
    tests = {"radius": 190000000 < a0 < a1 < 210000000,
             "energy": 1150000000 < e0 < e1 < 1170000000,
             "radius width": a1-a0 < 2000, "energy width": e1-e0 < 30000,
             "path lower": 1210000000 < lo < 1220000000,
             "path upper": 1210000000 < hi < 1220000000,
             "ceiling": hi < 1250000000}
    print("355", "minimum", a0, a1, "energy", e0, e1,
          "path", lo, hi, "in billionths")
    print("misses", [label for label, ok in tests.items() if not ok])
    save("bounds.csv", "phase_millionths k_left30 k_right30 radius9 energy9", bounds)
    save("path.csv", "interval sample_lower9 energy_upper9", costs)
