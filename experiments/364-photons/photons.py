"""364. Enclose photon costs and the rates for two centered disks."""
import csv
from fractions import Fraction as F
from math import ceil, comb, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
WIDTHS = (2, 4, 8, 16, 32, 64)
RADII = tuple(F(2)**j for j in (-5, -3, -2, -1, 0, 1, 2, 3))
SCALE = 1 << 256


class MoreBits(Exception):
    """A bound still overlaps a cutoff."""


class Bounds:
    def __init__(self, a, b=None):
        if b is None:
            b = a
        assert a <= b
        self.lo = F(floor(a*SCALE), SCALE)
        self.hi = F(ceil(b*SCALE), SCALE)

    def __add__(self, other):
        y = bounds(other)
        return Bounds(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bounds(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        y = bounds(other)
        values = (self.lo*y.lo, self.hi*y.lo, self.lo*y.hi, self.hi*y.hi)
        return Bounds(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = bounds(other)
        if y.lo <= 0:
            raise MoreBits("positive divisor")
        return self*Bounds(1/y.hi, 1/y.lo)

    def __lt__(self, other):
        y = bounds(other)
        if self.hi < y.lo:
            return True
        if self.lo > y.hi:
            return False
        raise MoreBits("comparison")

    def sqrt(self):
        if self.lo < 0:
            raise MoreBits("root")
        a = isqrt(floor(self.lo*SCALE**2))
        b = isqrt(floor(self.hi*SCALE**2))
        return Bounds(F(a, SCALE), F(b+int(b*b < self.hi*SCALE**2), SCALE))

    def integer(self, multiplier=1, rounding=floor):
        left, right = rounding(multiplier*self.lo), rounding(multiplier*self.hi)
        if left != right:
            raise MoreBits("rounding")
        return left


def bounds(x):
    return x if isinstance(x, Bounds) else Bounds(x)


def log_small(x):
    assert 1 <= x <= 2
    z = Bounds((x-1)/(x+1))
    z2 = z*z
    power = 2*z
    result = Bounds(0)
    for j in range(SCALE.bit_length()//3+1):
        result += power/(2*j+1)
        power *= z2
    tail = power/(2*j+3)/(1-z2)
    return Bounds(result.lo, result.hi+tail.hi)


def log(value):
    def at(x):
        assert x > 0
        shift = x.numerator.bit_length()-x.denominator.bit_length()
        if x < F(2)**shift:
            shift -= 1
        return log_small(x/F(2)**shift)+shift*LOG_TWO
    x = bounds(value)
    return Bounds(at(x.lo).lo, at(x.hi).hi)


def add(*polys):
    out = [0]*max(len(p) for p in polys)
    for p in polys:
        for i, c in enumerate(p):
            out[i] += c
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def mul(*polys):
    result = [1]
    for poly in polys:
        out = [0]*(len(result)+len(poly)-1)
        for i, a in enumerate(result):
            for j, b in enumerate(poly):
                out[i+j] += a*b
        result = out
    return result


def derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def radial(m, width):
    # With X=r² write r H'/H=P(X)/D(X). Clear X D².
    b, length = 64, (8*width)**2
    inner, outer = [b, 1], [length, 1]
    D = mul(inner, outer)
    P = add(mul([m*b], outer), mul([0, -2], inner))
    lhs = add(mul([0, 2], derivative(P), D), mul([0, -2], P, derivative(D)),
              mul(P, P), mul([-m*m], D, D))
    rhs = add(mul([-2*m*(m+1)*b, -m*m], outer, outer),
              mul([-4*m*b], D), mul([-4*length, 4], inner, inner))
    assert lhs == [0]+rhs
    assert 2*m*(m+1)+4*m+4 <= b
    assert F(length, 32) >= 1


def constants():
    # The two polynomials 2(1+z²)² ± (6z²−2) are nonnegative.
    assert add([2, 4, 2], [-2, 6]) == [0, 10, 2]
    assert add([2, 4, 2], [2, -6]) == [4, -2, 2] and 4 < 4*4*2
    assert 1+(F(9, 16)-1-F(16, 64)-3)/F(9, 2) > 0
    assert 1+(F(9, 16)-1+3)/F(9, 2) < 2
    constant = sum(F((-1)**(6-k), k) for k in range(1, 7))
    assert -1+14*constant == F(-289, 30)
    assert (1800-101)**2 < 4*1800*404
    H = 7*LOG_TWO-F(289, 60)
    assert Bounds(0) < H
    return H


def exposures(H, misses):
    low_log = -log(F(99, 2500))/2
    high_log = -log(F(1, 50))
    previous = None
    for width in WIDTHS:
        for m in (3, 4):
            radial(m, width)
        a = F(1, width**2)
        d = 1-a
        root = Bounds(d).sqrt()
        J = [log((1+root)/(1-root))/(2*root), -log(a)/(2*d)]
        for i in range(2, 10):
            J.append((J[i-2]-F(1, i-1))/d)
        z, half, w = [1-(i-1)*a*J[i] for i in (7, 8, 9)]
        affinity = half/(z*w).sqrt()
        assert Bounds(0) < w < half < z < 1
        assert Bounds(0) < affinity < 1
        denom = -log(affinity)
        counts = [(x/denom).integer(rounding=ceil) for x in (low_log, high_log)]
        assert 0 < counts[0] < counts[1]
        scaled = [a*n for n in counts]
        for i, name in enumerate(("necessary", "sufficient")):
            if previous and scaled[i] >= previous[i]:
                misses.append(("decrease", name, width))
            if width == 64:
                ratio = (H*scaled[i])/(low_log, high_log)[i]
                if not Bounds(F(3, 4)) < ratio < F(5, 4):
                    misses.append(("limit", name, width))
        previous = scaled
        values = [z, half, w, affinity, (1-affinity)/a]
        yield [width, *(v.integer(10**12) for v in values), *counts]


def mass(m, radius):
    end = 1+radius**2
    answer = Bounds(radius**2)-m*log(end)
    for j in range(2, m+1):
        answer += (-1)**j*comb(m, j)*(1-end**(1-j))/(j-1)
    return answer


def optimum(inner, annulus):
    values = [Bounds(0) for _ in range(257)]
    second = Bounds(0)
    for x, y in (inner, annulus):
        assert Bounds(0) < y < x
        slope = log(x/y)
        second += x*slope*slope
        geometric = [x, y]
        for _ in range(8):
            refined = [x]
            for a, b in zip(geometric, geometric[1:]):
                refined.extend(((a*b).sqrt(), b))
            geometric = refined
        for j, power in enumerate(geometric):
            values[j] += ((256-j)*x+j*y)/256-power
    lower = Bounds(max(v.lo for v in values), max(v.hi for v in values))
    upper = lower+second/(8*256**2)
    assert Bounds(0) < lower < upper
    return lower, upper


def threshold(inner, annulus):
    if not annulus[0] < 511*inner[0] or not 511*inner[1] < annulus[1]:
        return Bounds(0)
    exponents = []
    for x, y in zip(inner, annulus, strict=True):
        power = x
        for _ in range(9):
            power = (power*y/511).sqrt()
        exponents.append(x+y-512*power)
    value = Bounds(min(t.lo for t in exponents), min(t.hi for t in exponents))
    assert Bounds(0) < value
    return value


def apertures(H, misses):
    rates = {}
    for radius in RADII:
        inner = [mass(m, radius/2) for m in (3, 4)]
        annulus = [mass(m, radius)-inner[m-3] for m in (3, 4)]
        low, high = optimum(inner, annulus)
        rates[radius] = low, high
        rule = threshold(inner, annulus)
        assert rule < high
        if radius == F(1, 32) and not high*10**9 < H:
            misses.append(("small disks", radius))
        if (rule.lo > 0) != (radius <= F(1, 2)):
            misses.append(("positive rate", radius))
        if radius <= F(1, 2) and not 2*rule < low:
            misses.append(("half grid rate", radius))
        values = [inner[0], annulus[0], inner[1], annulus[1], low, high, rule]
        yield [radius, *(v.integer(10**24, ceil if j == 5 else floor)
                         for j, v in enumerate(values))]
    winner = rates[4][0]
    for radius, (_, upper) in rates.items():
        if radius != 4 and not upper < winner:
            misses.append(("best disks against", radius))
    if not 101*H < 200*winner:
        misses.append(("half full rate", 4))


def main():
    global SCALE, LOG_TWO
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for bits in (256, 512, 1024):
        SCALE = 1 << bits
        LOG_TWO = log_small(F(2))
        misses = []
        try:
            H = constants()
            first = list(exposures(H, misses))
            second = list(apertures(H, misses))
            break
        except MoreBits as problem:
            print("unresolved at", bits, "bits", problem)
    else:
        raise SystemExit("Unresolved comparisons. Tables unchanged.")
    assert len(first) == 6 and len(second) == 8
    for name, header, rows in (
        ("exposures.csv", "width z3 zhalf z4 affinity scaled_loss necessary sufficient", first),
        ("apertures.csv", "rho inner3 annulus3 inner4 annulus4 grid upper ratio", second),
    ):
        with (HERE / name).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)
    print("364 wrote 6 exposure and 8 aperture rows at", bits, "bits")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
