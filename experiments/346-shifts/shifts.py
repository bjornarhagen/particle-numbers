"""Cofactor obstructions and explicit product clocks for fixed carrier counts."""
import csv
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial, isqrt, lcm, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
Q = 2**1568
S = 2**208
BILLION = 10**9


def scaled_root(x, scale):
    d = (1+x*x)*scale**2
    n = isqrt(d)
    assert n*n <= d < (n+1)**2
    return n


def determinant(mat):
    if len(mat) == 1:
        return mat[0][0]
    return sum((-1)**i*row[0]*determinant([r[1:] for r in mat[:i]+mat[i+1:]])
               for i, row in enumerate(mat))


def floor9(low, high):
    assert low <= high and low*BILLION//1 == high*BILLION//1
    return low*BILLION//1


def challenge(k, M, shifts):
    h = M//8
    assert (M-h) % 2 == 0 and 2 <= M-h < M+(k+1)*h <= 2*M
    roots = [[scaled_root(j+M+r*h, Q) for j in shifts] for r in range(-1, k+2)]
    mat = [[a-2*b+c for a, b, c in zip(*roots[r:r+3], strict=True)]
           for r in range(k+1)]
    # Floor all roots, so each second difference has absolute
    # error at most two on this common scale.
    size = max(abs(x) for row in mat for x in row)+2
    pad = factorial(k)*k*2*size**(k-1)
    co = [(-1)**r*determinant(mat[:r]+mat[r+1:]) for r in range(k+1)]
    assert all(abs(a) > pad for a in co)
    for col in zip(*mat, strict=True):
        dot = sum(x*y for x, y in zip(col, co, strict=True))
        assert dot == 0
        cover = sum(abs(x)*pad+2*(abs(y)+pad) for x, y in zip(col, co, strict=True))
        assert -cover <= dot <= cover
    num, den = abs(sum(co)), sum(map(abs, co))
    e = (k+1)*pad
    assert den >= num > e
    lo = F(h*h*(num-e), 4*(den+e))
    hi = F(h*h*(num+e), 4*(den-e))
    return lo, hi


def moments(misses):
    for k in range(2, 7):
        last = {}
        for m in (4, 8, 12, 16, 20):
            M = 2**m
            cases = {"near": list(range(k)),
                     "split": [M+i if i % 2 == 0 else -3*M-i for i in range(k)],
                     "distant": [M*M+i for i in range(k)]}
            for label, shifts in cases.items():
                lo, hi = challenge(k, M, shifts)
                power = lo.numerator.bit_length()-lo.denominator.bit_length()
                if lo < F(2)**power:
                    power -= 1
                base = F(2)**power
                assert base <= lo <= hi < 2*base
                excluded = int(lo >= 1)
                assert excluded or hi < 1
                if label == "distant":
                    if excluded:
                        misses.append((k, m, label))
                else:
                    if m in (12, 20) and not excluded:
                        misses.append((k, m, label))
                    if label in last and last[label][1] >= lo:
                        assert last[label][0] >= hi
                        misses.append(("growth", k, m, label))
                    last[label] = lo, hi
                yield k, m, label, power, floor9(lo/base, hi/base), excluded


def largest_integer(test):
    low, high = 0, 1
    while test(high):
        high *= 2
    while high-low > 1:
        mid = (low+high)//2
        if test(mid):
            low = mid
        else:
            high = mid
    assert test(low) and not test(low+1)
    return low


def homogeneous(b, power):
    return sum(prod(t) for t in combinations_with_replacement(b, power))


def moment_design(k, M, B):
    scale = largest_integer(lambda x: x**k <= B**k*M**(k+2))
    positive = list(range(1, k))
    h1, h2, h3 = (homogeneous(positive, p) for p in (1, 2, 3))

    def test(x):
        return h3*scale**3-x*h2*scale**2+x*x*h1*scale-x**3 >= 0

    last = largest_integer(test)
    shifts = [x*scale for x in positive]+[-last]
    b = [F(j, scale) for j in shifts]
    r = [1/x for x in b]
    d = [F(1, 1)/prod(x-y for y in r if y != x) for x in r]
    L = [prod(y/(y-x) for y in r if y != x) for x in r]
    assert len(set(r)) == k
    assert sum(x**3*y for x, y in zip(b, L, strict=True)) == homogeneous(b, 3)
    assert sum(x**3*y for x, y in zip(b, d, strict=True)) == (
        (-1)**(k-1)*prod(b)*homogeneous(b, 2))
    p = [(1 if j > 0 else -1)*(1-F(1, 2*j*j)+F(3, 8*j**4)) for j in shifts]
    factors = [abs(x)**3*y for x, y in zip(b, p, strict=True)]
    num = sum(x*y for x, y in zip(factors, L, strict=True))
    den = sum(x*y for x, y in zip(factors, d, strict=True))
    assert den
    lam = -num/den
    weights = [x+lam*y for x, y in zip(L, d, strict=True)]
    for m in range(k):
        assert sum(x*y**m for x, y in zip(L, r, strict=True)) == int(m == 0)
        assert sum(x*y**m for x, y in zip(d, r, strict=True)) == int(m == k-1)
        target = lam if m == k-1 else int(m == 0)
        assert sum(x*y**m for x, y in zip(weights, r, strict=True)) == target
    coefficients = [2*w*abs(j)**3 for w, j in zip(weights, shifts, strict=True)]
    assert sum(x*y for x, y in zip(coefficients, p, strict=True)) == 0
    return scale, shifts, coefficients


def shifted_pair(M, r):
    p = M//2
    J = r*M*M//1
    assert J <= r*M*M < J+1
    shifts = [sign*J-p for sign in (1, -1)]
    coefficients = [J**3-2*M*M*J+sign*p for sign in (1, -1)]
    assert sum(shifts) == -2*p and shifts[0]-shifts[1] == 2*J
    assert sum(coefficients) == 2*J*(J*J-2*M*M)
    assert coefficients[0]-coefficients[1] == 2*p
    return J, shifts, coefficients


def evaluate(M, data):
    scale, shifts, coefficients = data
    unit = lcm(*(x.denominator for x in coefficients))
    integers = [int(x*unit) for x in coefficients]
    assert all(F(n, unit) == c for n, c in zip(integers, coefficients, strict=True))
    terms = [(x, [scaled_root(j+n, S) for n in range(-M, 2*M+1)])
             for j, x in zip(shifts, integers, strict=True)]
    denominator = 4*unit*S
    pad = sum(map(abs, integers))
    error = speed = 0
    lower = upper = None
    for a in range(1, M+1):
        for b in range(1, M+1):
            rates = [x*(roots[M+a+b]-roots[M+a-b]) for x, roots in terms]
            value = abs(sum(rates)-a*b*denominator)
            sensitivity = sum(map(abs, rates))
            assert sensitivity > pad
            error = max(error, value)
            speed = max(speed, sensitivity)
            # One unit of root error per difference. Keep both
            # sides of each positive tolerance before taking minima.
            margin = denominator//2-value
            if margin <= pad:
                assert margin+pad <= 0
                continue
            low = F(margin-pad, sensitivity+pad)
            high = F(margin+pad, sensitivity-pad)
            assert 0 < low <= high
            lower = low if lower is None else min(lower, low)
            upper = high if upper is None else min(upper, high)
    works = 2*(error+pad) < denominator
    if not works:
        assert 2*(error-pad) >= denominator
        lower = upper = F(0)
    power = M*scale**3
    uncertainty = F(pad, denominator)
    maximum = F(error, denominator)
    limit = F(speed, denominator)
    peak = max(map(abs, coefficients))/F(scale**3)
    fields = (scale, min(shifts), floor9(peak, peak),
              floor9(maximum-uncertainty, maximum+uncertainty),
              floor9((limit-uncertainty)/power, (limit+uncertainty)/power),
              floor9(power*lower, power*upper), int(works))
    return fields, maximum-uncertainty, maximum+uncertainty


def designs(misses):
    for M in (8, 16, 32, 64):
        for k in range(2, 7):
            for B in (1, 2, 4):
                fields, _, _ = evaluate(M, moment_design(k, M, B))
                predicted = k >= {1: 4, 2: 3, 4: 2}[B]
                if fields[-1] != predicted:
                    misses.append(("moment", M, k, B))
                yield M, k, "moment", B, *fields
        for r in (F(2, 3), F(3, 4), F(1)):
            fields, lo, hi = evaluate(M, shifted_pair(M, r))
            if fields[-1] != (2*r*r > 1):
                misses.append(("quartic", M, r))
            if M == 64:
                center, tol = 1/(4*r*r), F(1, 100)
                if not center-tol < lo <= hi < center+tol:
                    assert hi <= center-tol or lo >= center+tol
                    misses.append(("accuracy", r))
            yield M, 2, "quartic", r, *fields


def save(file, header, rows, expected):
    data = list(rows)
    assert len(data) == expected
    with (BASE/file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    misses = []
    save("moments.csv", "k m list exponent V9 excluded", moments(misses), 75)
    save("designs.csv", "M k design factor scale least peak9 error9 speed9 tolerance9 works",
         designs(misses), 72)
    print("346 tested 75 cofactor bounds and 72 clocks. Misses", misses)
