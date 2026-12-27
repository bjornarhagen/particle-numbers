"""Certify the three known growth rates and compare uniform Fourier blocks."""
import csv
from fractions import Fraction as F
from math import ceil, floor, gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
RATE_UNIT = 10**21
ROOT_UNIT = 10**30


class Polynomial(dict):
    """Rational coefficients on powers of up to four independent variables."""

    @staticmethod
    def of(x):
        if isinstance(x, Polynomial):
            return x
        return Polynomial({(0, 0, 0, 0): F(x)}) if x else Polynomial()

    def __add__(self, other):
        p = Polynomial(self)
        for key, value in self.of(other).items():
            p[key] = p.get(key, 0)+value
            if not p[key]:
                del p[key]
        return p

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({k: -x for k, x in self.items()})

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        result = Polynomial()
        for a, x in self.items():
            for b, y in self.of(other).items():
                key = tuple(i+j for i, j in zip(a, b, strict=True))
                result += Polynomial({key: x*y})
        return result

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self*F(1, n)


def identities():
    y, z, rho, a = [Polynomial({tuple(int(i == j) for j in range(4)): F(1)})
                    for i in range(4)]
    mixed = z+2*y*rho  # z is R v' and y is theta'
    assert mixed*mixed-3*y*y*rho*rho == z*z+4*y*z*rho+y*y*rho*rho
    x = 2-y-z
    h, d = (y+z)/2, (z-y)/2
    for s in (-1, 1):
        f2 = s*(x-rho)
        # Recover the coefficients in the two product rules of 373.
        assert 2*s*(x-rho) == 2*f2
        assert -3*s*f2 == -3*(x-rho)
        assert 3*h-h == 2*h
        assert -3*h*h+3*s*s*y*z == -3*d*d
        # 2jr=H−a. Substitute a²=3D²−2Ha for the magnitude a.
        a2 = 3*d*d-2*h*a
        assert -3*h*(h-a)+3*s*s*y*z == a*h-a2
        assert -s*(h-a)+s*h == s*a
        assert 3*h*h-2*h*a-a2 == 3*y*z
    square = y*y-y*z+z*z
    assert h*h+3*d*d == square
    assert 4*(square-h*h) == 3*(z-y)*(z-y)
    assert (2*y-z)*(2*y-z)-square == 3*y*(y-z)
    assert (2*z-y)*(2*z-y)-square == 3*z*(z-y)
    assert (y*y-y*x+x*x)-square == (x-z)*(z+x-y)
    # Fourier block trace and determinant. The two roots differ by 2 sqrt(...)/5.
    freq = 2*a/5
    assert 2*freq+F(6, 5) == 2*(2*a+3)/5
    det = freq*(freq+F(6, 5))-F(8, 5)*freq
    assert det == ((2*a+3)*(2*a+3)-(9+16*a))/25
    assert det == 4*a*(a-1)/25
    assert 64-13-18 > 0 and (64-13-18)**2 > 4*13*18


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(hi) if hi is not None else self.lo
        assert self.lo <= self.hi

    @staticmethod
    def of(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, other):
        y = self.of(other)
        return Interval(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        y = self.of(other)
        assert self.lo >= 0 and y.lo >= 0
        return Interval(self.lo*y.lo, self.hi*y.hi)

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = self.of(other)
        assert self.lo >= 0 and y.lo > 0
        return Interval(self.lo/y.hi, self.hi/y.lo)

    def sqrt(self):
        assert self.lo > 0
        low, high = self.lo*ROOT_UNIT**2, self.hi*ROOT_UNIT**2
        x, y = isqrt(floor(low)), isqrt(floor(high))
        return Interval(F(x, ROOT_UNIT), F(y+int(high != y*y), ROOT_UNIT))

    def rounded(self):
        lo, hi = floor(self.lo*RATE_UNIT), ceil(self.hi*RATE_UNIT)
        assert 0 < lo < hi
        return lo, hi


def magnitudes():
    k = Interval(F(151566170, 2**30), F(151566898, 2**30))
    delta = Interval(F(1, 10**7), F(1, 10**6))
    a, b, c = 2*k*k, 1-k*k-delta/2, 1-k*k+delta/2
    assert 0 < a.lo < a.hi < b.lo and delta.lo > 0

    def s(u, v):
        return (u*u-u*v+v*v).sqrt()

    ab, ac, bc = s(a, b), s(a, c), s(b, c)
    ya = 3*delta*delta/(4*(bc+(b+c)/2))
    yb = ac-(a+c)/2
    yc = ab-(a+b)/2
    gap = delta*((b+c-a)/(ac+ab)-F(1, 2))
    assert all(x.lo > 0 for x in (ya, yb, yc, gap))
    return ya, yb, yc, gap


def doubling(gap):
    # log 2 = 2 atanh(1/3)
    total, power = F(0), F(1, 3)
    for i in range(256):
        total += 2*power/(2*i+1)
        power /= 9
        if i < 64:
            continue
        top = total+2*power/(2*i+3)/F(8, 9)
        assert top-total < F(1, 2**160)
        lower = floor(total/gap.hi)
        upper = ceil(top/gap.lo)
        if (lower*gap.hi < total < top < (lower+1)*gap.hi
                and (upper-1)*gap.lo < total < top < upper*gap.lo):
            assert 0 < lower < upper
            return lower, upper
    raise ArithmeticError("Uncertain doubling times")


def bands(misses):
    ya, yb, yc, gap = magnitudes()
    roots = [x.rounded() for x in (ya, yb, yc, gap)]
    if roots[0][1] >= 4*10**8:
        misses.append("slow magnitude")
    if roots[3][0] <= 100000*roots[0][1]:
        misses.append("gap ratio")
    previous = None
    for i in range(-6, 7):
        gamma = F(2)**i
        values = (ya, yb, yc)
        radicals = [(gamma*gamma+4*x).sqrt() for x in values]
        rates = [(2*x/(gamma+r)).rounded()
                 for x, r in zip(values, radicals, strict=True)]
        difference = 2*gap/(radicals[1]+radicals[2])
        times = doubling(difference)
        if max(rates[1][0], rates[2][0]) >= min(rates[1][1], rates[2][1]):
            misses.append(("no overlap", i))
        if previous:
            for j in (0, 1):
                if times[j] <= previous[j]:
                    misses.append(("time ordering", i, j))
        previous = times
        if i == -1 and not (1900000 < times[0] < times[1] < 21000000):
            misses.append("half damping")
        fields = roots+rates+[difference.rounded()]
        yield (i, *sum(fields, ()), *times)


def compare(x, y):
    # Compare E(y) against E(x) for x < y.
    assert x < y
    a, b = 9+16*x, 9+16*y
    left = 64-a-b
    if left < 0:
        return 1
    value = 4*a*b-left*left
    return (value > 0)-(value < 0)


def magnitude(x):
    # Largest n with (5n/10^12+2x+3)^2 <= 9+16x.
    scale = 10**12
    top = 9+16*x
    shift = 2*x+3
    y = isqrt(floor(top*(scale*shift.denominator)**2))
    n = (y-scale*shift.numerator)//(5*shift.denominator)
    assert 0 < n and (F(5*n, scale)+shift)**2 <= top < (F(5*n+5, scale)+shift)**2
    return n


def counts(m, misses):
    unstable = sum(1 if j == 0 else 2 for j in range(m))
    neutral = sum(2 for j in range(m) if not j)
    signs = [l*l*(l*l-m*m) for l in range(-m, m+1)]
    fields = m, unstable, neutral, sum(x < 0 for x in signs), signs.count(0)
    if m == 1:
        return (*fields, 0, 0, 0, 0, 0)
    best = [1]
    for l in range(2, m):
        cmp = compare(F(best[0], m)**2, F(l, m)**2)
        if cmp < 0:
            best = [l]
        elif not cmp:
            best.append(l)
    first = best[0]
    order = m//gcd(m, first)
    flag = int(any(2*l == m for l in best))
    assert flag == (m == 2)
    if m == 6:
        assert best == [4] and order == 3
    if len(best) != 1:
        misses.append(("tie", m))
    near = (isqrt(7*m*m)+2)//4
    if first != near:
        misses.append(("nearest", m))
    if m <= 30 and m % 3 == 0 and order != 3:
        misses.append(("order", m))
    return (*fields, first, len(best), order, magnitude(F(first, m)**2), flag)


def save(name, labels, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    misses = []
    rates = list(bands(misses))
    phases = [counts(m, misses) for m in range(1, 65)]
    assert len(rates) == 13 and len(phases) == 64
    names = ("ya", "yb", "yc", "gap", "la", "lb", "lc", "rate_gap")
    header = " ".join(name+suffix for name in names for suffix in ("_lo21", "_hi21"))
    save("bands.csv", "i "+header+" time_lo time_hi", rates)
    save("counts.csv", "m negative zero uniform_neg uniform_zero first winners order size12 alternating",
         phases)
    print("376 half damping", rates[5], "six cells", phases[5])
    print("misses", misses)


if __name__ == "__main__":
    main()
