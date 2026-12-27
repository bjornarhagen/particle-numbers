"""438. Rebuild the weights in the power basis and test every box corner."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = {1: Q(1, 10), 2: Q(1, 2), 3: Q(3, 4)}


def read(name, fields, count):
    with (BASE/name).open(newline="") as stream:
        header, *data = csv.reader(stream)
    assert header == fields.split() and len(data) == count
    for row in data:
        values = tuple(int(x) for x in row)
        assert list(map(str, values)) == row and len(row) == len(header)
        yield values


def pi():
    lo, extra = Q(0), Q(0)
    for q in (2, 3):
        for i in range(128):
            lo += Q(4*(-1)**i, (2*i+1)*q**(2*i+1))
        extra += Q(4, 257*q**257)
    return lo, lo+extra


A, B = pi()


@lru_cache(maxsize=None)
def chebyshev(d):
    if d < 2:
        return [0, 1] if d else [1]
    result = [0]+[2*v for v in chebyshev(d-1)]
    for j, x in enumerate(chebyshev(d-2)):
        result[j] -= x
    return result


def coefficients(case, d):
    s = S[case]
    # Substitute 1/s-1 - cos(x)/s.
    power = [Q(0)]*(d+1)
    for j, v in enumerate(chebyshev(d)):
        for k in range(j+1):
            power[k] += v*comb(j, k)*(1/s-1)**(j-k)*(-1/s)**k
    terms = [Q(0)]*(d+1)
    for k, v in enumerate(power):
        for minus in range(k+1):
            terms[abs(k-2*minus)] += v*comb(k, minus)/2**k
    c = terms[0]
    assert c > 0 and sum(terms) == (-1)**d
    r = 2/s-1
    peak = sum(comb(d, 2*i)*r**(d-2*i)*(r*r-1)**i for i in range(d//2+1))
    assert sum(x*(-1)**j for j, x in enumerate(terms)) == peak
    assert all(x*(-1)**j > 0 for j, x in enumerate(terms))
    w = sum(abs(terms[j]/j) for j in range(1, d+1))/c
    assert w == sum((-1)**j*terms[j]/j for j in range(1, d+1))/c
    return c, w


def constant(points):
    vals = {0: Q(1)}
    for x in points:
        out = {}
        for power, y in vals.items():
            for l, a in ((-1, Q(-1, 2)), (0, x), (1, Q(-1, 2))):
                out[power+l] = out.get(power+l, 0)+a*y
        vals = out
    return vals[0]


def corners(d):
    k = d+1
    box = [[Q(2*i+1, 2*k)+Q(sign, 6*k) for sign in (-1, 1)] for i in range(k)]
    size = 0
    for i in range(k):
        top = Q(0)
        bottom = Q(1)
        for points in product(*box):
            assert 0 < points[0] < points[-1] < 1
            assert all(a < b for a, b in zip(points, points[1:]))
            others = points[:i]+points[i+1:]
            top = max(top, abs(constant(others)))
            bottom = min(bottom, prod(abs(points[i]-x) for x in others))
        assert top > 0 and bottom > 0
        # Find the smallest integer m with m/(6k) > pi times top/bottom.
        upper = 6*k*B*top/bottom
        m = -(-upper.numerator//upper.denominator)
        assert (m-1)*bottom < A*(6*k*top) < B*(6*k*top) < m*bottom
        size += 2*m
    return size


def earlier(m, p, d0):
    n = m*m
    j = 4*n
    labels = set(range(2, n+1))-{i*k for i in range(2, n+1) for k in range(2, n//i+1)}
    assert max(labels) == p and p % 2 and p+1 not in labels and p < n
    for k in range(2, 7):
        assert j > 3*k*B and 2*j > 3*k*B*(j-4*p-2)
    for l in range(1, d0+1):
        assert (2**l > j*(2*l+1)) == (l == d0)
    h = sum(Q(1, i) for i in range(1, d0+1))
    assert B*j*(2*d0+1)/2**(d0+1) + B*h/(4*h) < A
    assert (17**2 < 3*10**2 and
            10*((B/6)**3/6+Q(1, 4*j)) < Q(17, 20)-Q(1, 4*j))
    assert (B/6+Q(1, 10))**2 < Q(2, 5)
    return j


def working(j, case, e4, data):
    good = []
    for d in range(1, 33):
        c, w = data[case, d]
        lo = (4*A-e4*w)*d*c
        hi = (4*B-e4*w)*d*c
        if hi < 0:
            good.append(False)
        else:
            assert lo > 0
            val = (4*j)**2*S[case]
            assert val < lo**2 or val > hi**2
            good.append(val < lo**2)
    return 1+good.index(True)


def replay(test, details):
    weights = read("weights.csv", "case d Cn Cd Wn Wd", 96)
    orders = read("orders.csv", "M J case e4 d products prior L1 L2 L3 L4 L5 lower", 24)
    data = {}
    for case in S:
        for d in range(1, 33):
            c, w = coefficients(case, d)
            data[case, d] = c, w
            expected = case, d, c.numerator, c.denominator, w.numerator, w.denominator
            row = next(weights)
            test((case, d), "weights", row == expected)
            if details:
                print(*row)
    sizes = tuple(corners(d) for d in range(1, 6))
    test(0, "increasing costs", all(x < y for x, y in zip(sizes, sizes[1:])), True)

    for m, p, old, possible in ((10, 97, 14, 1), (20, 397, 16, 1),
                                (40, 1597, 18, 2), (80, 6397, 21, 3)):
        j = earlier(m, p, old)
        high = max([0]+[k+1 for k, size in enumerate(sizes) if size <= j])
        test(m, "collision", high == possible, True)
        choices = {}
        for case in S:
            for e4 in range(2):
                key = m, case, e4
                d = working(j, case, e4, data)
                choices[case, e4] = d
                bound = 1 if case == 1 else high+1
                expected = (m, j, case, e4, d, d*j, old if case == 2 else 0,
                            *((0,)*5 if case == 1 else sizes), bound)
                row = next(orders)
                test(key, "row", row == expected)
                test(key, "bounds", bound <= d)
                if details:
                    print(*row)
                if case == 2:
                    test(key, "gap", high+1 < d, True)
                    if j == 400:
                        test(key, "four", d == 4, True)
            difference = choices[case, 1]-choices[case, 0]
            test((m, case), "nested errors", difference >= 0)
            test((m, case), "noise", difference <= 1, True)
        test(m, "half", max(choices[2, e] for e in (0, 1))*2 < old, True)
        for e in (0, 1):
            test((m, e), "speed", choices[1, e] < choices[2, e] < choices[3, e], True)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(key, label, valid, forecast=False):
        nonlocal hits
        if valid:
            hits += 1
        elif forecast:
            misses.append((key, label))
        else:
            unresolved.append((key, label))

    replay(test, details)
    print("438 checked 96 harmonic weights and 24 order comparisons.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve check differences before using the affected results")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
