"""404 independent replay using threshold tests and direct circle moments."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path


SCALE = 10**12
TYPES = [(0, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1)]


def read(name, header, count):
    with Path(__file__).with_name(name+".csv").open(encoding="ascii", newline="") as fh:
        actual, *rows = csv.reader(fh)
    assert actual == header.split() and len(rows) == count
    return iter(rows)


@cache
def bounds(x, y=0):
    """Find the outward integers for SCALE (x + sqrt(y))."""
    scaled = x*SCALE
    square = y*SCALE*SCALE
    den, num = scaled.denominator, scaled.numerator
    top = den**2*square.numerator
    bot = square.denominator
    left, right = -SCALE, 4*SCALE
    while right > left+1:
        k = (left+right)//2
        offset = k*den-num
        if offset <= 0 or offset**2*bot <= top:
            left = k
        else:
            right = k
    offset = left*den-num
    same = offset >= 0 and offset**2*bot == top
    return left, left if same else right


@cache
def candidates(a):
    A = a+F(1, 2)
    c = 2*a-1
    P, Q = F(1, 2)+(c+2*a)/8, F(1, 2)+(c-2*(1-a))/8
    # The average at the two endpoints is max(r,P).
    zero = max(bounds(0, a+Q*Q), bounds(0, a), bounds(P))
    # For plus, compare w=-1, w=1 and w=r/(P+Q).
    left = bounds((A+P)/2)
    right = left if a <= P**2 else bounds((A-P)/2, a)
    rw = a/(P+Q)
    assert a < (P+Q)**2
    sq = a-2*P*rw+P**2*a/(P+Q)**2+Q**2*(1-a/(P+Q)**2)
    stationary = bounds((A+rw)/2, sq/4)
    # For minus, -rw and R(w) both reach their largest values at -1.
    minus = bounds((P-A)/2, a)
    return {1: max(left, right, stationary), 0: zero, -1: minus}


def replay(tests, details):
    records = read("branches", "L i j lo point hi cell paired_hi", 60)
    prior = {}
    L = 6
    while L <= 3072:
        data = [candidates(F(i, L)) for i in range(L+1)]
        found = {}
        for i, j in TYPES:
            low, high = -SCALE, -SCALE
            for n, value in enumerate(data):
                other = data[L-n][j]
                pt = value[i][0]+other[0]
                if pt > low:
                    low, first = pt, n
                if n < L:
                    ub = data[n+1][i][1]+other[1]
                    if ub > high:
                        high, cell = ub, n
            if (i, j) in prior:
                assert prior[i, j][0] <= low and high <= prior[i, j][2]
            found[i, j] = low, first, high, cell
            assert low <= high
        sums = {}
        exact = {(0, 0): bounds(0, F(41, 16)), (0, -1): bounds(F(11, 8)),
                 (-1, -1): bounds(-F(3, 8), 2)}
        for i, j in TYPES:
            low, _, high, _ = found[i, j]
            if (i, j) in exact:
                floor, ceil = exact[i, j]
                assert low <= floor <= ceil <= high
            else:
                cap = {(1, 1): 2, (0, 1): F(9, 5), (1, -1): F(8, 5)}[i, j]
                assert F(low, SCALE) < cap
            opposite, = [v for k, v in found.items() if sorted(k) == sorted([-i, -j])]
            total = high+opposite[2]
            expect = (L, i, j, *found[i, j], total)
            assert next(records) == list(map(str, expect))
            if details and L == 3072:
                print("404", *expect)
            if (i, j) != (0, 0):
                sums[i, j] = F(total, SCALE)
        if L == 48:
            tests["separation"] = all(v < F(16, 5) for v in sums.values())
        L *= 2
        prior = found
    assert max(sums.values()) < F(16, 5)
    tests["closest"] = sums[0, 1] == sums[0, -1] > max(v for (i, j), v in sums.items() if i)


def integrate(directions, last=None):
    """Integrate three factors, optionally times one linear form."""
    # A triple stands for (x V1+y V2) / sqrt(2)^d.
    moments = {(0, 0): F(1), (2, 0): F(1, 2), (0, 2): F(1, 2),
               (4, 0): F(3, 8), (2, 2): F(1, 8), (0, 4): F(3, 8)}
    pair = [0, 0]
    for choices in product([0, 1, 2], repeat=3):
        for end in ([1, 2] if last else [0]):
            monomial = (*choices, end)
            value = moments.get((monomial.count(1), monomial.count(2)), 0)
            if not value:
                continue
            powers = 0
            for direction, axis in zip((*directions, last), monomial):
                if axis:
                    value *= direction[axis-1]
                    powers += direction[2]
            pair[powers % 2] += value/2**((powers+1)//2)
    return tuple(pair)


def coefficients():
    # Recover (2 P(correct)-1) sqrt(1+t^2), in the basis 1, sqrt(2), t, t sqrt(2).
    scores = []
    for sign in [-1, 1]:
        success = [F(0)]*4
        for u, v, w in product([-1, 1], repeat=3):
            first = [(u, 0, 0), (0, v, 0), (-w*v, w*u, 1)]
            assert integrate(first) == (1, 0)
            records = {}
            for answer in [-1, 1]:
                k = sign*answer
                constant = integrate(first, (k*u, k*v, 1))
                slope = integrate(first, (-k*w*v, k*w*u, 1))
                records[answer] = constant+slope
            for index, value in enumerate(records[sign]):
                assert records[-sign][index] == -value
                success[index] += F(value, 8)
        scores.append(success)
    assert scores[0] == scores[1] == [0, F(1, 2), F(3, 8), 0]
    return scores[0][1], scores[0][2]


def root(a, b, precision):
    # Integer bounds for precision*sqrt(a/b).
    target = a*precision**2
    low, high = 0, 2*precision
    assert 0 < target < b*high**2
    while high-low > 1:
        mid = (low+high)//2
        if b*mid*mid <= target:
            low = mid
        else:
            high = mid
    return low, high


def order(q, coeff):
    # Outward bounds on J use the linear numerator from integration.
    b, c = coeff
    unit = 10**18
    while True:
        x, y = root(2, 1, unit)
        candidates = []
        for j in range(q+1):
            lo, hi = root(q*q+j*j, q*q, unit)
            low = (1+(b*x+c*unit*j/q)/hi)/2
            high = (1+(b*y+c*unit*j/q)/lo)/2
            candidates.append((low, high, j))
        candidates.sort(reverse=True)
        if any(v[1] >= u[0] for u, v in zip(candidates, candidates[1:])):
            unit *= unit
            continue
        if any(int(SCALE*l) != int(SCALE*h) for l, h, _ in candidates[:2]):
            unit *= unit
            continue
        assert candidates[0][0] > F(1, 2)
        nearest = int((b*x*3*q)/(4*unit)+F(1, 2))
        assert nearest == int((b*y*3*q)/(4*unit)+F(1, 2))
        return candidates[:2], nearest


def angles(tests, details):
    records = read("angles", "p q winner runner lo hi runner_lo runner_hi", 13)
    coeff = coefficients()
    ideal, upper = bounds(F(1, 2), F(41, 256))
    best = F(0)
    half, passes, close = [], [], []
    for p in range(13):
        q = 2**p
        [(low, high, j), (other, _, runner)], nearest = order(q, coeff)
        first = int(SCALE*low)
        second = int(SCALE*other)
        row = (p, q, j, runner, first, first+1, second, second+1)
        assert next(records) == list(map(str, row))
        assert high*SCALE < ideal and F(j, q) >= 0
        if p and F(j, q) != chosen:
            assert low > best
        best, chosen = high, F(j, q)
        if chosen == F(1, 2):
            half.append(p)
        if low > F(9, 10):
            passes.append(p)
        else:
            assert high < F(9, 10)
        if F(upper, SCALE)-low < F(1, 10**6):
            close.append(p)
        else:
            assert F(ideal, SCALE)-high > F(1, 10**6)
        tests["nearest", p] = j == nearest
        if details:
            print("404", *row)
    tests["half"] = passes[:1] == [1] and set(range(1, 5)).issubset(half)
    tests["millionth"] = close[:1] == [5]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    opts = parser.parse_args()
    tests = {}
    replay(tests, opts.details)
    angles(tests, opts.details)
    print("404 verified 60 branch enclosures and 13 slope comparisons")
    print("Forecast misses", [name for name, ok in tests.items() if not ok])
