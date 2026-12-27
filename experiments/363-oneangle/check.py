"""363. Replay the angle controls by integer gaps and secant slopes."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SIZES = [4**i for i in range(3, 9)]
SCALE = 1 << 1024


class NeedPrecision(Exception):
    """A comparison still needs a tighter interval."""


def require_separation(condition, name):
    if not condition:
        raise NeedPrecision(name)


class Interval:
    """Rational endpoints rounded out after each operation."""
    def __init__(self, a, b=None):
        if b is None:
            b = a
        assert a <= b
        self.a = Q(floor(a*SCALE), SCALE)
        self.b = Q(ceil(b*SCALE), SCALE)

    def __add__(self, other):
        y = interval(other)
        return Interval(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.b, -self.a)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        y = interval(other)
        values = (self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b)
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = interval(other)
        require_separation(y.a > 0, "denominator")
        return self*Interval(1/y.b, 1/y.a)

    def __pow__(self, exponent):
        assert exponent >= 0
        if exponent == 0:
            return Interval(1)
        if exponent == 1:
            return self
        half = self**(exponent//2)
        return half*half*self if exponent % 2 else half*half

    def sqrt(self):
        require_separation(self.a >= 0, "root")
        low = isqrt(floor(self.a*SCALE**2))
        high = isqrt(floor(self.b*SCALE**2))
        high += int(high*high < self.b*SCALE**2)
        return Interval(Q(low, SCALE), Q(high, SCALE))

    def integer(self):
        lo, hi = ceil(self.a), floor(self.b)
        assert lo <= hi
        require_separation(lo == hi, "integer")
        return lo

    def trillionths(self):
        lo, hi = floor(10**12*self.a), floor(10**12*self.b)
        require_separation(lo == hi, "floor")
        return lo


def interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def identities(h, D):
    g = 3 if h in (2, 8) else 1
    n = {1: 2, 2: 1, 3: 1, 4: 1, 8: 4}[h]
    k = {1: 5, 2: 3, 3: 4, 4: 5, 8: 33}[h]
    possible = set(range(5-g, 4+g))-{4}
    for modulus in (8, 4, 17):
        residues = {(x*x-D*y*y) % modulus for x in range(modulus) for y in range(modulus)}
        possible = {x for x in possible if x % modulus in residues}
    assert not possible
    a, b = Q(h*h+2, 2), Q(h, 2)
    u, v = a**3+3*a*b*b*D, 3*a*a*b+b**3*D
    assert u.denominator == v.denominator == 1
    u, v = int(u), int(v)
    assert u*u-D*v*v == 1 and min(u, v) > 0
    diff = k*k-D*n*n-4
    assert abs(diff) == g
    for _ in range(4):
        z = D*n*n+4
        assert k*k-z == diff and (isqrt(4*z)+1)//2 == k
        assert isqrt(z)**2 < z
        n, k = n*u+k*v, k*u+D*n*v
    return g


def scan(h, results):
    D = h*h+4
    g = identities(h, D)
    previous, current = 0, h
    ties = shifted = extra = 0
    best = None
    for n in range(1, SIZES[-1]+1):
        value = D*n**2+4
        k = (isqrt(4*value)+1)//2
        gap = abs(k**2-value)
        tie = gap == 0
        seven = isqrt(49*value)
        offset = seven**2 == 49*value and (seven-n) % 7 == 0
        assert tie == (n == current)
        assert offset == (n == current and current % 7 == 0)
        ties += tie
        shifted += offset
        if tie:
            previous, current = current, (h*h+2)*current-previous
        else:
            assert gap >= g
            # 256 gap < k+√value, with a strict comparison.
            test = 256*gap-k
            extra += test < 0 or test**2 < value
            if best is None or gap*best.b.denominator <= (2*k+1)*best.b.numerator:
                distance = Interval(gap)/(k+Interval(value).sqrt())
                if best is None or distance.b < best.a:
                    best, winner = distance, (n, k, gap)
                else:
                    require_separation(distance.a > best.b, "range winner")
        if n in SIZES:
            require_separation((best*(2*Interval(value).sqrt()+Q(1, 2))).a >= g,
                               "gap bound")
            results["winning gap", h, n] = winner[2] == g
            if n >= 4096:
                results["extra acceptances", h, n] = 3*n < 512*extra < 5*n
            yield h, n, ties, shifted, extra, *winner, (n*best).trillionths()


def samples(h, parity, kappa):
    D = h*h+4
    root = Interval(D).sqrt()
    r = (root+h)/2
    lam = r*r
    a = (r**parity)/root
    b = Interval(2*parity-1)/(root*r**parity)
    radius2 = Q(kappa, D)
    flat = kappa == 4 and parity == 0
    curvature = -radius2*(4*a*b+radius2)/(8*a**3)

    @cache
    def at(i):
        power = lam**i
        y = Interval(1)/(power*power)
        count = (a*power+b/power).integer()
        assert count > 0
        # Check the signed identity using the root formula for P_(2i+δ−1).
        index = 2*i+parity-1
        prior = ((r**index-Interval((-1)**index)/(r**index))/root).integer()
        assert (h*count+2*prior)**2 == D*count**2+4*(-1)**parity
        if flat:
            value = a-b*y
            assert value.a > 0
        else:
            value = ((a+b*y)**2+radius2*y).sqrt()
        return y, value

    def measure(j, s, t):
        (x, u), (y, v), (z, w) = at(j), at(j+s), at(j+t)
        assert x.a > y.b and y.a > z.b and z.a > 0
        if flat:
            assert curvature.a <= 0 <= curvature.b
            return 0, 0, 1
        slope23 = (2*a*b+radius2+b*b*(y+z))/(v+w)
        slope13 = (2*a*b+radius2+b*b*(x+z))/(u+w)
        answer = (b*b-slope23*slope13)/(u+v)
        require_separation(answer.a*answer.b > 0, "sign")
        sign = 1 if answer.a > 0 else -1
        assert sign == (1 if kappa < 4 and parity == 0 else -1)
        relative = (sign*answer)/(sign*curvature)
        if relative.a > Q(99, 100) and relative.b < Q(101, 100):
            close = 1
        else:
            require_separation(relative.b < Q(99, 100) or relative.a > Q(101, 100),
                               "relative comparison")
            close = 0
        return sign, answer.trillionths(), close
    return measure


def reconstruct():
    results, limits, triples = {}, [], []
    for h in [1, 2, 3, 4, 8]:
        limits.extend(scan(h, results))
        for parity, kappa in product(range(2), (1, 4, 9)):
            measure = samples(h, parity, kappa)
            for index in range(5):
                j = 2**index
                for s, t in [(1, 2), (2, 5), (1, 8)]:
                    key = h, parity, kappa, j, s, t
                    sign, value, close = measure(j, s, t)
                    triples.append((*key, sign, value, close))
                    if j >= 4:
                        results[("curvature", *key)] = close == 1
                    elif h == j == 1 and sign:
                        results[("curvature", *key)] = close == 0
    return limits, triples, results


def compare(name, header, expected, count):
    with (BASE / name).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == header.split()
        saved = list(reader)
    assert len(saved) == len(expected) == count
    for i, row in enumerate(expected):
        assert saved[i] == list(map(str, row)), (name, i+1)


def main(details):
    global SCALE
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for bits in (1024, 2048, 4096):
        SCALE = 1 << bits
        try:
            limits, triples, results = reconstruct()
            break
        except NeedPrecision as error:
            print("unresolved at", bits, "bits", error)
    else:
        raise SystemExit("Unresolved numerical comparisons.")
    compare("ranges.csv", "h M ties shifted extra n k gap scaled", limits, 30)
    compare("triples.csv", "h parity kappa j s t sign scaled close", triples, 450)
    if details:
        for h, M, hits, shifted, extra, n, k, gap, scaled in limits:
            print("h", h, "M", M, "ties", hits, shifted, "extra", extra,
                  "winner", n, k, "gap", gap, "scaled trillionths", scaled)
        for j in (1, 2, 4, 8, 16):
            current = [r for r in triples if r[3] == j and r[6] != 0]
            print("j", j, "within 1 percent", sum(r[-1] for r in current), "of", len(current))
    print("363 checked 30 ranges and 450 triples at", bits, "bits")
    print(len(results)-sum(results.values()), "missed forecasts")
    for key, hit in results.items():
        if not hit:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
