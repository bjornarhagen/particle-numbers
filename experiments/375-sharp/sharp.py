"""375. Check the radial identity and enclose photon costs at high accuracy."""
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
RECIPROCALS = (4, 100, 128, 2**64, 2**1024)


class Polynomial(dict):
    """Sparse coefficients keyed by the sorted string of variables."""

    def __add__(self, y):
        result = Polynomial(self)
        for key, value in poly(y).items():
            result[key] = result.get(key, 0)+value
            if not result[key]:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({key: -value for key, value in self.items()})

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        result = Polynomial()
        for a, x in self.items():
            for b, z in poly(y).items():
                result += Polynomial({"".join(sorted(a+b)): x*z})
        return result

    __rmul__ = __mul__


def poly(x):
    return x if isinstance(x, Polynomial) else Polynomial({"": x})


def radial(m):
    R, l, w, f, slope = (Polynomial({key: 1}) for key in "Rlwfs")
    b = 12
    P = 1+F(1, 2)*l
    second = P*P+F(1, 2)*l*l
    V = 1+2*l+F(5, 4)*l*l
    assert V == second+P*l and V-P*P == l+l*l
    gu = -P*w
    guu = second*w*w-P*l*(1-w*w)
    zz = 1-b*b*l*l-w*w
    gzz = second*zz-P*l*(1-zz)
    assert guu+gzz == 1+F(1, 4)*l*l-V*b*b*l*l
    # Apply the radial Laplacian to U^(-1/2)g and then to the product
    # with c_m. The common angular term is absent on both sides.
    first = gu-F(1, 2)*R
    second_u = guu-R*gu+F(3, 4)*R*R
    core = F(2*m, b*b)*slope
    actual = ((1-b*b*R*R)*second_u+(R+b*b*R*R*R)*first+gzz
              +2*m*f*R*first+core)
    a, t, Y, Z = b*l, b*w*R, b*R*R, F(m, b)*f
    claimed = (1+F(1, 4)*l*l-V*(a*a+t*t)+P*a*Y-2*P*t*(Y+Z)
               +F(1, 4)*R*R-F(5, 4)*Y*Y-m*f*R*R+core)
    assert actual == claimed
    assert all(key.count(letter) <= 4 for key in actual for letter in key)
    # Remainders after the square estimates have nonnegative factors.
    assert (Y+Z)*(Y+Z)+V*t*t+2*P*t*(Y+Z) == (Y+Z+P*t)*(Y+Z+P*t)+(l+l*l)*t*t
    assert 2*(F(1, 2)*Y*Y+V*a*a-P*a*Y-F(1, 4)*l*l) == (
        (Y-P*a)*(Y-P*a)+(2*V-P*P-F(1, 2*b*b))*a*a)


def margins():
    b = 12
    for m in (3, 4):
        radial(m)
        n, p = 2*m+2, 2*m+3
        assert 2*3*4*p*3 < 32**2
        assert 2**p*3 < 128**2
        assert F(2, 3)**2 < F(1, 2) and 3*128*3 <= 2**11
        assert F(1, 2)+F(9, 8) < 2 and 16**p*4 <= 2**46
        assert 3**(n//2) > factorial(n//2)
        assert n+46+22 <= 78 and 2*33+4 == 70
        assert 1 <= F(n, 8) and F(64, 43)*F(11, 9) < 2
        assert 1-F(9, 16)+F(16, 64) < 2
        assert 1-F(1, 2*b*b) > 0 and 4-1 >= 2
        assert m*m > m+F(1, 2)
        assert 2*b+F(5, 4)+1+m+4*m+4*m*m < b*b
        assert 4*b+F(5, 4)+1+1+m*m < b*b
    assert F(1, 2)/(1-F(1, 20)) <= 1
    assert F(1, 20)*F(1, 10)-F(1, 20)**2 == F(1, 400)
    assert 2*400*2**79+1 < 2**89
    assert 2*b*b < 18**2 and 64-5-b > 18
    assert 2*b*b > (b+1)**2 and b*b+5**2 == (b+1)**2
    assert 2*F(1, 2)**2 == F(1, 2)  # e>2 gives strict separation
    assert 2*(b+18+5) == 70 and 2*(18-b) == 12
    assert 2*12 < 8*2**(128-70) and 4*12 < 64
    assert 89+6 == 95 and 2*104-140 == 68


class Refine(Exception):
    """Tighten bounds at an undecided comparison."""


@dataclass(frozen=True)
class Interval:
    a: F
    b: F

    def __add__(self, y):
        if isinstance(y, Interval):
            return Interval(self.a+y.a, self.b+y.b)
        return Interval(self.a+y, self.b+y)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.b, -self.a)

    def __sub__(self, y):
        return self+(-y)

    def __mul__(self, k):
        x, y = self.a*k, self.b*k
        return Interval(min(x, y), max(x, y))

    __rmul__ = __mul__

    def __lt__(self, y):
        if not isinstance(y, Interval):
            y = Interval(y, y)
        if self.b < y.a:
            return True
        if self.a > y.b:
            return False
        raise Refine("comparison")

    def rounded(self, rounding=floor):
        if rounding(self.a) != rounding(self.b):
            raise Refine("rounding")
        return rounding(self.b)

    def save(self):
        return (self*10**9).rounded()


def odd_series(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    p, q = z.numerator, z.denominator
    a, b, low, high = p, q, 0, 0
    length = BITS//3+2
    for j in range(length):
        den = (2*j+1)*b
        low += 2*S*a//den
        high -= (-2*S*a)//den
        a *= p*p
        b *= q*q
    high -= (-2*S*a*q*q)//((2*length+1)*b*(q*q-p*p))
    return Interval(F(low, S), F(high, S))


def log(x):
    if isinstance(x, Interval):
        if x.a <= 0:
            raise Refine("outer log")
        return Interval(log(x.a).a, log(x.b).b)
    x = F(x)
    assert x > 0
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < F(2)**k:
        k -= 1
    return odd_series(x/F(2)**k)+TWO*k


def exponent(value, rounding):
    assert value.a > 0
    k = Interval(value.a/TWO.b, value.b/TWO.a).rounded(rounding)
    left = k-1 if rounding is ceil else k
    assert TWO*left < value < TWO*(left+1)
    return k


def range_test(x, j, misses):
    def lower(s):
        return 2*s-140+log(F(x+s, x))*F(1, 2)-95*TWO

    s = 1
    while lower(s) < TWO:
        s += 1
    assert lower(s-1) < TWO < lower(s)
    if s != 104:
        misses.append(("doubling", j, s))
    r = lower(104)
    if not 3*TWO < r < 4*TWO:
        misses.append(("fixed increase", j))
    return s, r


def tables(misses):
    assert TWO*98 < 68
    first_u = first_v = None
    prev = None
    additions = {r: (log(400*log(4*r)), log(log(F(r, 2))*F(1, 2))) for r in RECIPROCALS}
    cores, costs = [], []
    gaps = {r: [] for r in RECIPROCALS}
    for j in range(6, 25):
        x = 2**j
        a = 2*x+70+log(2**156*(x+33))*F(1, 2)
        b = 2*x-70+log(F(3*(x-23), 144))*F(1, 2)
        u = log(F(x+33, x))*F(1, 2)
        v = log(F(x, x-23))*F(1, 2)
        assert TWO < b < a
        assert a < 2*x+70+(79+F(j, 2))*TWO
        assert 2*x-70+F(j, 2)*TWO-log(12) < b
        if prev:
            for name, value, old in zip("uv", (u, v), prev, strict=True):
                if not value < old:
                    misses.append(("decrease", name, j))
        prev = u, v
        if first_u is None and u < F(1, 100):
            first_u = j
        if first_v is None and v < F(1, 100):
            first_v = j
        if (u < v) != (j == 6):
            misses.append(("ordering", j))
        s, r104 = range_test(x, j, misses)
        cores.append([j, x, a.save(), b.save(), u.save(), v.save(), s, r104.save()])
        for r in RECIPROCALS:
            U, V = a+additions[r][0], b+additions[r][1]
            c, f = exponent(U, ceil), exponent(V, floor)
            assert 0 < f < c
            costs.append([j, r, U.save(), V.save(), c, f, c-f])
            gaps[r].append(c-f)
            if not 293 <= c-f <= 297:
                misses.append(("gap", j, r, c-f))
            if r == 100 and j >= 10:
                if not U+30*TWO < 2*x+4+log(20000)+21*j*TWO:
                    misses.append(("upper improvement", j))
                if not 2*x-1276+1700*TWO < V:
                    misses.append(("lower improvement", j))
        if gaps[4][-1]-gaps[2**1024][-1] != 2:
            misses.append(("reduction", j))
    for r, column in gaps.items():
        if max(column)-min(column) > 2:
            misses.append(("spread", r))
    for name, first in zip("uv", (first_u, first_v), strict=True):
        if first != 11:
            misses.append(("first below .01", name, first))
    return cores, costs


def main():
    global BITS, S, TWO
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    margins()
    for BITS in (192, 384, 768):
        S = 1 << BITS
        TWO = odd_series(F(2))
        misses = []
        try:
            cores, costs = tables(misses)
            break
        except Refine as why:
            print("unresolved at", BITS, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons. Tables unchanged.")
    assert len(cores) == 19 and len(costs) == 95
    for file, columns, rows in (
        ("cores.csv", "j X a b1 u v s R104", cores),
        ("budgets.csv", "j r U V c f gap", costs),
    ):
        with (HERE / file).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(columns.split())
            writer.writerows(rows)
    print("375 wrote 19 core and 95 budget bounds at", BITS, "bits")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
