"""Weighted two-wave comparator, placement, binary shots and uneven phases."""
import csv
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
RANGES = (1, 2, 3, 4, 5, 6, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128, 255, 256, 511)
S = 1 << 100


def nearest(x):
    return (x*10**6+F(1, 2))//1


def rounded(lo, hi):
    assert lo <= hi and nearest(lo) == nearest(hi), (lo, hi)
    return nearest(lo)


class I:
    """Closed interval in units of 1/S. Arithmetic rounds outward."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(v):
        return v if isinstance(v, I) else I(v*S//1, -(-v*S//1))

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __abs__(self):
        if self.lo >= 0:
            return self
        return -self if self.hi <= 0 else I(0, max(-self.lo, self.hi))

    def __add__(self, value):
        b = I.of(value)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, value):
        return self+(-value)

    def __rsub__(self, value):
        return -self+value

    def __mul__(self, value):
        b = I.of(value)
        p = self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, value):
        b = I.of(value)
        assert b.lo > 0
        return self*I(S*S//b.hi, -(-S*S//b.lo))

    def __rtruediv__(self, value):
        return I.of(value)/self

    def save(self):
        return rounded(F(self.lo, S), F(self.hi, S))


def pi(n):
    return 4*sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for d in (2, 3) for k in range(n))


PI = I(I.of(pi(72)).lo, I.of(pi(73)).hi)


def trig(angle):
    assert -2*S < angle.lo <= angle.hi < 2*S
    arg = F(angle.lo+angle.hi, 2*S)
    error = F(2**61, factorial(61))+F(angle.hi-angle.lo, 2*S)
    result = []
    for first in (0, 1):
        p = sum((-1)**(k//2)*arg**k/factorial(k) for k in range(first, 61, 2))
        result.append(I(I.of(p-error).lo, I.of(p+error).hi))
    return result


def roots(m):
    a, b = trig(PI/(2*m))
    u, v = (a.lo+a.hi)//2, (b.lo+b.hi)//2
    assert (a.hi-u)**2+(b.hi-v)**2 < 8**2
    x, y = S, 0
    values = []
    for j in range(4*m):
        radius = 32*j
        values.append((I(x-radius, x+radius), I(y-radius, y+radius)))
        x, y = (u*x-v*y)//S, (v*x+u*y)//S
    return values


def identity(v, expected):
    assert abs(v-expected).hi*10**12 < S


def label(value):
    if 2*value.lo > S:
        return 1
    if 2*value.hi < -S:
        return -1
    assert -S <= 2*value.lo and 2*value.hi <= S
    return 0


def apparatus(n, grid, misses):
    m, r = n+1, (n+1)//2
    indices = [4*j+2 for j in range(r)]
    w, g = [], I.of(0)
    for j in indices:
        x, y = grid[j]
        weight = 2*(1+x)/(m*y)
        assert weight.lo > 0
        w.append(weight)
        g += weight*abs(x)
    total = sum(w)
    if n == 1:
        identity(total, 1)
        identity(g, 0)
        total, g = I.of(1), I.of(0)
    assert total.lo >= S and g.hi <= total.lo and (g-total+1).lo >= 0
    # Primal response on the entire signed range and both aliases.
    for k in range(-n-2, n+3):
        value = sum(a*grid[j*k % (4*m)][1] for j, a in zip(indices, w, strict=True))
        sign = (k > 0)-(k < 0)
        expected = sign if abs(k) < m else 0 if abs(k) == m else -sign
        identity(value, expected)
    # The dual polynomial, including its zero coefficients.
    coeff = []
    for k in range(1, m):
        z = sum(grid[k*j % (4*m)][1] for j in indices)
        if r*k % m:
            assert z.lo > 0
        else:
            identity(z, 0)
            z = I.of(0)
        coeff.append(4*(m-k)*z/(m*m))
    identity(sum(coeff)-total, 0)
    for j in range(2, 4*m, 4):
        val = sum(a*grid[k*j % (4*m)][1] for k, a in enumerate(coeff, 1))
        identity(val, (j < 2*m)-(j > 2*m))

    for factor in (F(2, 5), F(3, 4)):
        co, si = trig(factor/total)
        misplaced = co-g*si
        if factor < F(1, 2):
            assert label(misplaced) == 1
        elif (label(misplaced) == 1) != (n == 1):
            misses.append((n, "placement", label(misplaced)))
    output = n, r, total.save(), (1/(2*total)).save(), g.save(), misplaced.save()
    return output, w, total


def tail(k, cut, a, d):
    # Exact binomial tail for probability a/d, starting at cut.
    assert 0 <= a <= d and 1 <= cut <= k
    if a == d:
        return F(1)
    term = comb(k, cut)*a**cut*(d-a)**(k-cut)
    result = term
    for j in range(cut, k):
        term, remainder = divmod(term*(k-j)*a, (j+1)*(d-a))
        assert remainder == 0
        result += term
    return F(result, d**k)


def shots(n, total, misses):
    probability = (1+1/total)/2
    d = 1 << 60
    p, q = probability.lo*d//S, -(-probability.hi*d//S)
    assert q-p <= 2 and 0 < p <= q <= d
    for k in (9, 49, 225, 961):
        edge = k*(1+1/(2*total))/2
        assert edge.lo//S == edge.hi//S
        cut = edge.lo//S+1
        assert label(total*F(2*cut-k, k)) == 1
        assert label(total*F(k-2*cut, k)) == -1
        assert label(total*F(2*cut-2-k, k)) != 1
        # At the lower threshold the number of negative shots has
        # precisely the positive-order law and the same cutoff.
        assert label(total*F(k-2*cut+2, k)) != -1
        tie = 1-2*tail(k, cut, 1, 2)
        low, high = tail(k, cut, p, d), tail(k, cut, q, d)
        assert 0 <= tie <= 1 and 0 <= low <= high <= 1
        assert high-low <= F(k*(q-p), d)
        assert 1-tie <= 4*F(total.lo, S)**2/k
        assert 1-low <= 4*(F(total.lo, S)**2-1)/k
        if tie > high:
            misses.append((n, k, "tie easier"))
        else:
            assert tie <= low
        if n == 511 and k == 9 and min(tie, high) >= F(1, 2):
            assert min(tie, low) >= F(1, 2)
            misses.append((n, k, "worst >= 50%"))
        if n == 511 and k == 961 and min(tie, low) <= F(99, 100):
            assert min(tie, high) <= F(99, 100)
            misses.append((n, k, "worst <= 99%"))
        yield n, k, (total*total/k).save(), nearest(tie), rounded(low, high)


def distort(n, grid, weights, misses):
    m = n+1
    for inv in (2, 4, 8, 16, 32):
        r = F(1, inv)
        score = I.of(0)
        for j, weight in enumerate(weights):
            index = 4*j+2
            co, si = grid[index]
            u = F(index, 4*m)
            if u >= r:
                corr = -si*(1-2*r)
            else:
                a, b = grid[(2*index*inv) % (4*m)]
                real = 1-r-u+(r-u)*a+r*b/(2*PI)
                imag = (r-u)*b+r*(1-a)/(2*PI)
                corr = co*imag-si*real
            score += weight*corr
        power, result = (1-r)**2, label(score)
        if inv >= 8:
            assert 1-2*power < F(-1, 2) and result == -1
        if inv == 4 and result != -1:
            misses.append((n, "quarter arc", result))
        yield n, r, power, score.save(), result


def save(filename, fields, rows):
    with (BASE / filename).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    weights, errors, distortion, misses = [], [], [], []
    for n in RANGES:
        grid = roots(n+1)
        record, w, total = apparatus(n, grid, misses)
        weights.append(record)
        errors.extend(shots(n, total, misses))
        if n in (3, 7, 15, 31, 63, 127):
            distortion.extend(distort(n, grid, w, misses))
    if not any(row[1] == F(1, 2) and row[-1] == 0 for row in distortion):
        misses.append("no tie at half arc")
    save("weights.csv", "N sites weight6 threshold6 G6 misplaced6", weights)
    save("errors.csv", "N K mse6 equal6 order6", errors)
    save("distortion.csv", "N width power score6 answer", distortion)
    print("332 weight, noise and distortion rows", len(weights), len(errors), len(distortion),
          "misses", misses)
