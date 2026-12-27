"""354. Independent exact checks of both moment and window tables."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import comb, factorial, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
RADII = range(1, 5)
POWERS = (2, 3, 4, 8)
BLOCKS = (10**6, 10**12, 10**24)
NAMES = ("center", "tilt")


def table(name, fields, count):
    with (HERE / name).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == fields.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def determinant(matrix):
    n = len(matrix)
    total = Q(0)
    for perm in permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for j in range(n) for i in range(j))
        total += (-1)**inversions * prod(matrix[i][perm[i]] for i in range(n))
    return total


def solve(matrix, rhs):
    den = determinant(matrix)
    assert den != 0
    result = []
    for col in range(len(rhs)):
        replaced = [row[:col]+[b]+row[col+1:] for row, b in zip(matrix, rhs, strict=True)]
        result.append(determinant(replaced)/den)
    for row, b in zip(matrix, rhs, strict=True):
        assert sum(a*x for a, x in zip(row, result, strict=True)) == b
    return result


def rule(k, s):
    H = [[s[i+j] for j in range(k)] for i in range(k)]
    for size in range(1, k+1):
        if determinant([row[:size] for row in H[:size]]) <= 0:
            return "matrix"
    p = solve(H, [-s[i+k] for i in range(k)])+[Q(1)]
    last, count = 0, 0
    for j in range(65):
        value = sum(c*j**i*64**(k-i) for i, c in enumerate(p))
        if not value:
            if j == 0 or j == 64:
                return "nodes"
            continue
        if value*last < 0:
            count += 1
        last = value
    return p if count == k else "nodes"


def extension(k, p, original):
    """Evaluate each monomial by reducing it modulo the node polynomial."""
    values = []
    for degree in range(19):
        remainder = [Q(0)]*degree+[Q(1)]
        while len(remainder) > k:
            top = remainder.pop()
            shift = len(remainder)-k
            for i in range(k):
                remainder[shift+i] -= top*p[i]
        values.append(sum(v*original[i] for i, v in enumerate(remainder)))
    assert values[:2*k] == original
    for offset in range(19-k):
        assert sum(c*values[i+offset] for i, c in enumerate(p)) == 0
    return values


def cancellation(k, m, e):
    worst = []
    for start, step in [(0, 1), (Q(1, 2), 1), (1, -1)]:
        t = [start+Q(step*i, 2**24) for i in range(1, k+1)]
        V = [[x**j for x in t] for j in range(k)]
        weights = solve(V, m[:k])
        if start == 0:
            peak = max(abs(v) for v in weights)
        errors = [m[j]-sum(weights[i]*t[i]**j for i in range(k)) for j in range(2*k+1)]
        assert not any(errors[:k])
        worst.append(max(map(abs, errors)))
        assert worst[-1] >= e/4**k
    return peak, min(worst)


def normalized_cosine(d):
    # Real part of (x+i*sin(theta))^d with x=cos(theta).
    shape = [Q(0)]*(d+1)
    for a in range(d//2+1):
        for b in range(a+1):
            value = (-1)**(a+b)*comb(d, 2*a)*comb(a, b)
            shape[d-2*a+2*b] += Q(value, 2**(d-1))
    assert shape[-1] == 1
    return shape


def columns():
    # Column i equals the twice-integrated i-th term of the binomial series.
    cols = []
    poly = [1]
    for i in range(19):
        scale = Q((-1)**i*(2*i+1)*comb(2*i, i), 4**i)
        col = [Q(0)]*39
        newer = [0]*(len(poly)+2)
        for j, c in enumerate(poly):
            col[j+2] = scale*c/((j+1)*(j+2))
            newer[j+1] += 2*c
            newer[j+2] += c
        cols.append(col)
        poly = newer
    return cols


INTEGRALS = columns()


class Audit:
    def __init__(self, r, k):
        self.k = k
        self.d = d = 2*k+2
        self.gamma = Q(r-1, r*r)
        self.m = m = [
            prod((Q((2*j+2)*r-1, (2*j+3)*r) for j in range(i)), start=Q(1))
            for i in range(19)
        ]
        q = rule(k, m)
        assert isinstance(q, list)
        e = sum(c*m[i+k] for i, c in enumerate(q))
        self.A = A = self.gamma*prod(range(3, 4*k+2, 2))*e/factorial(d)
        D = A/2**(d-1)
        assert e > 0
        if k == 1:
            assert 36*A == self.gamma*Q((2*r-1)*(r+1), r*r)
        if (r, k) == (2, 1):
            assert q[0] == Q(-1, 2) and 64*A == 512*D == 1
        if (r, k) == (2, 2):
            assert q[1] == -1 and q[0]+Q(1, 10) == Q(1, 4)
            assert 3200*A == 102400*D == 7
        self.e = e
        self.peak, gap = cancellation(k, m, e)
        self.fields = [r, k, d, "|".join(str(v) for v in q[:k]), e, A, D, self.peak, gap]

    @cache
    def bounds(self, mode, j):
        k, d, m = self.k, self.d, self.m
        h = Q(1, 2**j)
        factor = self.A*h**d
        shape = [0]*d+[1] if mode == "center" else normalized_cosine(d)
        ideal = [factor*c for c in shape]+[Q(0)]*(38-d)
        # Cancel the desired error column by column, working in z.
        todo = [ideal[i]/h**i for i in range(d)]
        first = []
        for i in range(2*k):
            col = INTEGRALS[i]
            amount = todo[i+2]/col[i+2]
            first.append(m[i]-amount/self.gamma)
            for degree in range(i+2, d):
                todo[degree] -= amount*col[degree]
        assert not any(todo[2:])
        p = rule(k, first)
        if isinstance(p, str):
            return p
        s = extension(k, p, first)
        if mode == "center":
            assert s[:2*k] == m[:2*k] and m[2*k]-s[2*k] == self.e
        P = ideal[:2]+[Q(0)]*37
        for i, col in enumerate(INTEGRALS):
            weight = self.gamma*(m[i]-s[i])
            for degree, c in enumerate(col):
                if c:
                    P[degree] += weight*c*h**degree
        assert P[:d] == ideal[:d]
        radius = (1+h)**2-1
        assert 0 < radius < 1 and s[0] > 0
        series = radius**19*(20/(1-radius)+radius/(1-radius)**2)
        tail = h*h*self.gamma*(1+s[0])*series/2
        even, odd = sum(P[::2]), sum(P[1::2])
        lo = max(Q(0), abs(even)+abs(odd)-tail)
        norm = sum(ideal)
        hi = norm+tail+sum(abs(P[i]-ideal[i]) for i in range(d, 39))
        assert 0 <= lo <= hi and norm > 0
        return lo, hi, norm


def enclosure(lo, hi, unit):
    return [lo//unit, -((-hi)//unit)]


def window(audit, r, mode, X):
    reason = "cap"
    for j in range(3, 25):
        values = audit.bounds(mode, j)
        if isinstance(values, str):
            reason = values
            continue
        lo, hi, _ = values
        threshold = Q(2**j, 2*r*((2**j+1)*X+2**j))
        if hi < threshold:
            return [r, audit.k, mode, X, j, X >> j, reason]+enclosure(lo, hi, threshold/10**9)
        reason = "error"
    raise AssertionError(("open", r, audit.k, mode, X))


def square():
    assert 97**2 < 9500 and 103**2 > 10500
    # The other radical also exceeds .97 throughout the interval.
    assert 97**2*800 < 761*100**2
    assert 195-103+97 > 180
    assert 5**4*5*10**8 < 12*18*197**4
    assert 4*1050001*12 < 10**8


def check(details):
    square()
    coefficients = table("constants.csv",
                         "r k d monic e A D peak gap center_lo6 center_hi6 tilt_lo6 tilt_hi6", 16)
    blocks = table("windows.csv", "r k design X j half previous lo9 hi9", 96)
    tests, widths = {}, {}
    for r in POWERS:
        for k in RADII:
            audit = Audit(r, k)
            row = audit.fields.copy()
            if k > 1:
                tests["weight", r, k] = audit.peak > (2**20)**(k-1)
            for mode in NAMES:
                result = audit.bounds(mode, 24)
                assert isinstance(result, tuple), (r, k, mode, result)
                lo, hi, norm = result
                tests["limit", r, k, mode] = Q(99, 100) <= lo/norm <= hi/norm <= Q(101, 100)
                row.extend(enclosure(lo, hi, norm/10**6))
            saved = next(coefficients)
            assert saved == list(map(str, row)), ("constants", saved, row)
            if details:
                print("r", r, "k", k, "A", audit.A, "D", row[6], "limits", *row[-4:])
            for mode in NAMES:
                for X in BLOCKS:
                    reference = window(audit, r, mode, X)
                    saved = next(blocks)
                    assert saved == list(map(str, reference)), ("windows", saved, reference)
                    widths[r, k, mode, X] = reference[5]
    for r in POWERS:
        for X in BLOCKS:
            for k in RADII:
                c, t = (widths[r, k, mode, X] for mode in NAMES)
                tests["tilt", r, k, X] = t >= c
                if X == BLOCKS[-1]:
                    tests["strict tilt", r, k, X] = t > c
                if details:
                    print("r", r, "X", X, "k", k, "center", c, "tilt", t)
            for mode in NAMES:
                tests["second movie", r, mode, X] = widths[r, 2, mode, X] > widths[r, 1, mode, X]
    assert len(tests) == 132
    print("354 checked 16 constants and 96 windows")
    print(len(tests)-sum(tests.values()), "missed forecasts of", len(tests))
    for key, ok in tests.items():
        if not ok:
            print("miss", *key)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
