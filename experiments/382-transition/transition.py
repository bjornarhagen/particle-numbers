"""Check transfer identities and the finite phase thresholds of study 382."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12


class Poly(dict):
    """Sorted monomials in single-letter variables, with S²=13."""

    @staticmethod
    def of(x):
        if isinstance(x, Poly):
            return x
        return Poly({"": F(x)}) if x else Poly()

    def __add__(self, other):
        result = Poly(self)
        for k, x in self.of(other).items():
            result[k] = result.get(k, 0)+x
            if not result[k]:
                del result[k]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self+(-self.of(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        result = Poly()
        for name, a in self.items():
            for key, b in self.of(other).items():
                k = "".join(sorted(name+key))
                factor = 13 if "SS" in k else 1
                result += Poly({k.replace("SS", ""): a*b*factor})
        return result

    __rmul__ = __mul__


def symbols(names):
    return (Poly({ch: F(1)}) for ch in names)


def identities():
    # p=1/w, q=Dw, r=V-D.
    p, g, q, r = symbols("pgqr")
    matrix = ((0, g, p, 0), (0, 0, 0, 1), (-q, 0, 0, 0), (0, r, -g, 0))
    assert sum(matrix[i][i] for i in range(4)) == 0

    def apply(vector):
        return [sum(x*y for x, y in zip(row, vector, strict=True)) for row in matrix]

    def skew(a, b):
        return a[0]*b[2]+a[1]*b[3]-a[2]*b[0]-a[3]*b[1]

    first = list(symbols("abcd"))
    second = list(symbols("efhi"))
    assert not skew(apply(first), second)+skew(first, apply(second))
    x, t, u = symbols("xtu")
    xz = 2*x-x*x-1
    assert (xz*xz+(t-4)*x*xz+(2-2*t+u)*x*x ==
            x*x*x*x-t*x*x*x+u*x*x-t*x+1)
    assert xz*(xz-(2-t)*x) == (1-x)*(1-x)*(x*x-t*x+1)
    z = r-F(1, 12)*r*r+F(1, 360)*r*r*r
    assert {k: a for k, a in (z*(z-r)).items() if len(k) <= 3} == {"rrr": -F(1, 12)}
    s, = symbols("S")
    other = (F(1, 2)*s-1)*(F(1, 2)*s-1)
    right = 2*x-F(1, 2)+s
    assert right*right-(9+16*x) == 4*(x-F(1, 4))*(x-other)


class Bounds:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    @staticmethod
    def of(x):
        return x if isinstance(x, Bounds) else Bounds(x)

    def __sub__(self, v):
        v = self.of(v)
        return Bounds(self.lo-v.hi, self.hi-v.lo)

    def __mul__(self, v):
        v = self.of(v)
        choices = [a*b for a in (self.lo, self.hi) for b in (v.lo, v.hi)]
        return Bounds(min(choices), max(choices))

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = self.of(v)
        assert v.lo > 0
        return self*Bounds(1/v.hi, 1/v.lo)

    def store(self):
        lo, hi = self.lo*UNIT, self.hi*UNIT
        if floor(lo) != floor(hi) or ceil(lo) != ceil(hi) or self.hi-self.lo > F(1, 2**128):
            raise ArithmeticError("output precision")
        return floor(lo), ceil(hi)


def constants(scale):
    def atan(q):
        total = F(0)
        for i in range(512):
            term = F((-1)**i, (2*i+1)*q**(2*i+1))
            if abs(term)*scale*64 < 1:
                return Bounds(min(total, total+term), max(total, total+term))
            total += term
        raise ArithmeticError("atan")

    pi = 16*atan(5)-4*atan(239)
    pi = Bounds(floor(scale*pi.lo), ceil(scale*pi.hi))/scale
    s = isqrt(13*scale**2)
    assert s*s < 13*scale**2 < (s+1)**2
    return pi, Bounds(s, s+1)/scale


def sine(x, scale):
    """Outward bounds in units 1/scale, with argument in the same units."""
    assert 0 < x < 2*scale
    low = high = a = b = x
    for n in range(2, 256, 2):
        den = n*(n+1)*scale**2
        a, b = a*x*x//den, (b*x*x+den-1)//den
        negative = n % 4 == 2
        if b <= 2:
            return (low-b, high) if negative else (low, high+b)
        if negative:
            low, high = low-b, high-a
        else:
            low, high = low+a, high+b
    raise ArithmeticError("sine")


def packed(*args):
    return sum((x.store() for x in args), ())


def tables(bits):
    scale = 2**bits
    pi, s = constants(scale)

    def level(angle):
        left, right = floor(angle.lo*scale), ceil(angle.hi*scale)
        assert 0 < left <= right and 2*right < scale*pi.lo
        sn = Bounds(sine(left, scale)[0], sine(right, scale)[1])/scale
        return 4*sn*sn

    exact = {F(1, 6): 1, F(1, 4): 2, F(1, 3): 3, F(1, 2): 4}

    @lru_cache(None)
    def z(index):
        return Bounds(exact[index]) if index in exact else level(pi*index)

    start = level(pi*(s-3)/2)
    assert start.hi-start.lo < F(1, 2**128)
    critical = []
    for m in range(4, 129, 2):
        levels = [z(F(k, m)) for k in range(1, m//2+1)]
        if any(not (x.hi < start.lo or x.lo > start.hi) for x in levels):
            raise ArithmeticError("cutoff comparison")
        k = sum(x.hi < start.lo for x in levels)
        assert 1 <= k < m//2
        assert levels[k-1].hi < start.lo <= start.hi < levels[k].lo
        critical.append((m, k, *packed(levels[0], start-levels[k-1], levels[k]-start)))
    patterns = []
    for k in range(1, 9):
        for m in (64, 128, 256, 512, 1024):
            angle = 2*pi*k/m
            r = angle*angle
            assert 0 < r.lo <= r.hi < start.lo
            current, following = z(F(k, m)), z(F(k+1, m))
            u = 12*current*(r-current)/(r*r*r)
            patterns.append((k, m, *packed(r, r-current, following-r, u)))
    return start, critical, patterns


def score(start, critical, patterns):
    assert len(critical) == 63 and len(patterns) == 40
    misses = []
    if not F("2.65") < start.lo <= start.hi < F("2.66"):
        misses.append("uniform cutoff")
    closest = {}
    previous = 0
    for m, k, zlo, zhi, alo, ahi, blo, bhi in critical:
        assert 0 < zlo <= zhi and 0 < alo <= ahi and 0 < blo <= bhi
        assert k-previous in (0, 1) and (m > 6 or k == 1)
        previous = k
        closest[m] = min(alo, blo), min(ahi, bhi)
    if closest[76][1] >= min(lo for m, (lo, _) in closest.items() if m != 76):
        misses.append(("closest", min(closest, key=closest.get)))
    last = {}
    for k, m, rl, rh, al, ah, bl, bh, ul, uh in patterns:
        assert 0 < rl <= rh and al <= ah and bl <= bh and ul <= uh
        if al <= 0 or bl <= 0:
            misses.append(("faster pairs", k, m))
        if not 9*UNIT < 10*ul <= 10*uh < 10*UNIT:
            misses.append(("normalized determinant", k, m))
        if k in last and ul <= last[k]:
            misses.append(("increase", k, m))
        last[k] = uh
    return misses


def save(name, header, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    for bits in (192, 256, 384, 512):
        try:
            start, critical, patterns = tables(bits)
        except ArithmeticError:
            continue
        break
    else:
        raise ArithmeticError("Unresolved phase bounds")
    misses = score(start, critical, patterns)
    save("critical.csv", "m pairs z1_lo12 z1_hi12 left_lo12 left_hi12 right_lo12 right_hi12",
         critical)
    save("patterns.csv", "k m r_lo12 r_hi12 left_lo12 left_hi12 right_lo12 right_hi12 "
         "u_lo12 u_hi12", patterns)
    print("382 uniform cutoff in trillionths", start.store())
    print("closest row", min(critical, key=lambda row: min(row[4], row[6])))
    print("misses", misses)


if __name__ == "__main__":
    main()
