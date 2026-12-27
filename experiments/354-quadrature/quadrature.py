"""354. Certify root-tracking intervals with exact quadrature moments."""
import csv
from fractions import Fraction as F
from functools import cache
from math import ceil, comb, factorial, floor, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
ORDER = 18
MODES = ("center", "tilt")
CENTERS = (10**6, 10**12, 10**24)


def rising(x, i):
    return prod((x+j for j in range(i)), start=F(1))


def moments(beta):
    m = [F(1)]
    for i in range(ORDER):
        m.append(m[-1]*(1-beta/2+i)/(F(3, 2)+i))
    return m


def monic(s, k):
    """Positive pivots and a monic polynomial orthogonal to 1 through t^(k−1)."""
    rows = [s[i:i+k]+[-s[i+k]] for i in range(k)]
    for col in range(k):
        pivot = rows[col][col]
        if pivot <= 0:
            return None
        rows[col] = [v/pivot for v in rows[col]]
        for i in range(k):
            if i != col:
                factor = rows[i][col]
                rows[i] = [a-factor*b for a, b in zip(rows[i], rows[col], strict=True)]
    q = [row[-1] for row in rows]+[F(1)]
    for i in range(k):
        assert sum(q[j]*s[i+j] for j in range(k+1)) == 0
    return q


def evaluate(coeff, t):
    value = F(0)
    for c in reversed(coeff):
        value = value*t+c
    return value


def interior_roots(q):
    samples = [evaluate(q, F(i, 64)) for i in range(65)]
    signs = [v > 0 for v in samples if v]
    changes = sum(a != b for a, b in zip(signs, signs[1:]))
    return samples[0] != 0 and samples[-1] != 0 and changes == len(q)-1


def test_clusters(k, m, e, misses, r):
    step = [F(i, 2**24) for i in range(1, k+1)]
    defects, sizes = [], []
    for nodes in (step, [F(1, 2)+x for x in step], [1-x for x in step]):
        weights = []
        for t in nodes:
            # Integrate the cardinal polynomial at t against the target moments.
            poly = [F(1)]
            for u in nodes:
                if t != u:
                    poly = [(a-u*b)/(t-u) for a, b in zip([0]+poly, poly+[0], strict=True)]
            assert evaluate(poly, t) == 1 and len(poly) == k
            weights.append(sum(c*m[i] for i, c in enumerate(poly)))
        s = [sum(w*t**j for w, t in zip(weights, nodes, strict=True)) for j in range(2*k+1)]
        assert s[:k] == m[:k]
        defects.append(max(abs(s[i]-m[i]) for i in range(2*k+1)))
        assert 4**k*defects[-1] >= e
        sizes.append(max(map(abs, weights)))
    if k >= 2 and sizes[0] <= 2**(20*(k-1)):
        misses.append(("weight", r, k))
    return sizes[0], min(defects)


def chebyshev(d):
    a, b = [0, 1], [1]
    for _ in range(2, d+1):
        a, b = [x-y for x, y in zip([0]+[2*v for v in a], b+[0, 0], strict=True)], a
    out = [F(x, 2**(d-1)) for x in a]
    assert out[-1] == 1 and sum(out) == F(1, 2**(d-1))
    return out


def kernel(j):
    """Coefficients in the node t of the integrated z^(j+2) term."""
    row = [F(0)]*(min(ORDER, j)+1)
    for i in range((j+1)//2, len(row)):
        row[i] = ((-1)**i * rising(F(3, 2), i) * comb(i, j-i) * 2**(2*i-j)
                  / (factorial(i)*(j+1)*(j+2)))
    return row


POLYS = [kernel(j) for j in range(2*ORDER+1)]


def dot(poly, values):
    return sum(c*values[i] for i, c in enumerate(poly))


class Model:
    def __init__(self, r, k):
        self.r, self.k, self.d = r, k, 2*k+2
        self.beta = beta = F(1, r)
        self.gamma = beta*(1-beta)
        self.m = m = moments(beta)
        self.q = q = monic(m, k)
        assert q is not None and interior_roots(q)
        self.e = sum(a*b*m[i+j] for i, a in enumerate(q) for j, b in enumerate(q))
        self.A = self.gamma*2**(2*k)*rising(F(3, 2), 2*k)*self.e/factorial(self.d)
        self.D = self.A/2**(self.d-1)
        assert self.e > 0 and self.A > self.D > 0
        if k == 1:
            assert self.A == self.gamma*(2-beta)*(1+beta)/36
        if (r, k) == (2, 1):
            assert q == [F(-1, 2), 1] and (self.A, self.D) == (F(1, 64), F(1, 512))
        if (r, k) == (2, 2):
            assert q == [F(1, 4)-F(1, 10), -1, 1]
            assert (self.A, self.D) == (F(7, 3200), F(7, 102400))
        self.Q = chebyshev(self.d)

    def rule(self, target):
        # Solve the triangular equations for the prescribed Taylor coefficients.
        residual = []
        for j in range(2*self.k):
            poly = POLYS[j]
            residual.append((target[j+2]/self.gamma-dot(poly[:-1], residual))/poly[-1])
        s = [self.m[j]-v for j, v in enumerate(residual)]
        p = monic(s, self.k)
        if p is None:
            return "matrix"
        if not interior_roots(p):
            return "nodes"
        for j in range(ORDER-self.k+1):
            value = -dot(p[:-1], s[j:j+self.k])
            if j < self.k:
                assert s[j+self.k] == value
            else:
                s.append(value)
        assert len(s) == ORDER+1
        return s

    @cache
    def bound(self, mode, j):
        delta = F(1, 2**j)
        d = self.d
        shape = self.Q if mode == "tilt" else [F(0)]*d+[F(1)]
        target = [self.A*c*delta**(d-i) for i, c in enumerate(shape)]
        s = self.rule(target)
        if isinstance(s, str):
            return s
        assert s[0] > 0
        k = self.k
        diff = [a-b for a, b in zip(self.m, s, strict=True)]
        if mode == "center":
            assert all(x == 0 for x in diff[:2*k]) and diff[2*k] == self.e
        poly = target[:2]+[self.gamma*dot(row, diff) for row in POLYS]
        assert len(poly) == 39 and poly[:d] == target[:d]
        scaled = [c*delta**i for i, c in enumerate(poly)]
        rho = delta*(2+delta)
        assert 0 < rho < 1
        tail = self.gamma*(1+s[0])*delta**2*rho**19*(20-19*rho)/(2*(1-rho)**2)
        ideal = [self.A*delta**d*x for x in shape]+[0]*(len(poly)-len(shape))
        base = (self.D if mode == "tilt" else self.A)*delta**d
        low = max(F(0), abs(sum(scaled))-tail, abs(evaluate(scaled, -1))-tail)
        high = base+sum(abs(x-y) for x, y in zip(scaled, ideal, strict=True))+tail
        assert 0 <= low <= high
        return low, high, base


def square_example():
    X, delta = 10**6, F(1, 20)
    a, b, c = F(97, 100), F(103, 100), F(95, 100)
    assert a**2 < 1-delta < 1+delta < b**2
    assert c**2 < (1+(1-delta)**2)/2
    assert 2-delta-b+c > F(18, 10)
    E = F(12, 10**8)
    assert (delta/(1+a))**4 / (2*F(18, 10)) < E
    assert 2*(X*(1+delta)+1)*E < F(1, 2)


def constants_row(model, misses):
    r, k, d = model.r, model.k, model.d
    peak, gap = test_clusters(k, model.m, model.e, misses, r)
    coeff = "|".join(map(str, model.q[:-1]))
    row = [r, k, d, coeff, model.e, model.A, model.D, peak, gap]
    for mode in MODES:
        result = model.bound(mode, 24)
        assert not isinstance(result, str), (r, k, mode, result)
        low, high, base = result
        if 100*low < 99*base or 100*high > 101*base:
            misses.append(("limit", r, k, mode))
        row.extend([floor(10**6*low/base), ceil(10**6*high/base)])
    return row


def window_row(model, mode, X):
    previous = "cap"
    for j in range(3, 25):
        result = model.bound(mode, j)
        if isinstance(result, str):
            previous = result
            continue
        low, high, _ = result
        scale = 2*(X*(1+F(1, 2**j))+1)/model.beta
        if scale*high >= 1:
            previous = "error"
            continue
        return [model.r, model.k, mode, X, j, X//2**j, previous,
                floor(10**9*scale*low), ceil(10**9*scale*high)]
    raise AssertionError(("no window", model.r, model.k, mode, X))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    square_example()
    constants, windows, misses = [], [], []
    for r in (2, 3, 4, 8):
        width = {}
        for k in range(1, 5):
            model = Model(r, k)
            constants.append(constants_row(model, misses))
            for mode in MODES:
                for X in CENTERS:
                    row = window_row(model, mode, X)
                    windows.append(row)
                    width[k, mode, X] = row[5]
                    if k == 2 and row[5] <= width[1, mode, X]:
                        misses.append(("second movie", r, mode, X))
            for X in CENTERS:
                gain = width[k, "tilt", X]-width[k, "center", X]
                if gain < 0:
                    misses.append(("tilt", r, k, X))
                if X == 10**24 and gain <= 0:
                    misses.append(("strict tilt", r, k, X))

    assert len(constants) == 16 and len(windows) == 96
    for name, fields, rows in (
        ("constants", "r k d monic e A D peak gap center_lo6 center_hi6 tilt_lo6 tilt_hi6", constants),
        ("windows", "r k design X j half previous lo9 hi9", windows),
    ):
        with (BASE / (name+".csv")).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
    print("354 wrote 16 constants and 96 windows")
    print(len(misses), "missed forecasts of 132")
    for case in misses:
        print("miss", *case)


if __name__ == "__main__":
    main()
