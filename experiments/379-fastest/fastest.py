"""Certify the shifted form and bound the nearest growth rates on repeated rings."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
C = F(62, 100)
UNIT = 10**12


class Poly(dict):
    """Sparse polynomials keyed by tuples of variable names."""

    @staticmethod
    def of(x):
        if isinstance(x, Poly):
            return x
        return Poly({(): F(x)}) if x else Poly()

    def __add__(self, rhs):
        out = Poly(self)
        for key, x in self.of(rhs).items():
            out[key] = out.get(key, 0)+x
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -x for key, x in self.items()})

    def __sub__(self, rhs):
        return self+-self.of(rhs)

    def __rsub__(self, lhs):
        return -self+lhs

    def __mul__(self, rhs):
        out = Poly()
        for k, x in self.items():
            for l, y in self.of(rhs).items():
                out += Poly({tuple(sorted(k+l)): x*y})
        return out

    __rmul__ = __mul__

    def derivative(self, name):
        out = Poly()
        for key, value in self.items():
            if name in key:
                j = key.index(name)
                out[key[:j]+key[j+1:]] = value*key.count(name)
        return out


def variables(names):
    return [Poly({(name,): F(1)}) for name in names.split()]


def square(x):
    return x*x


def identities():
    a, b, c, p, r, rho, y = variables("A B C p r rho y")
    t = b-rho
    n = (b-a)*(c-b)  # 2B N
    q = r*r*rho-2*r*p+F(1, 2)
    w = n+2*b*t*q    # 2B w
    # 2 B rho times the two squared components, with 2 B p² = A C.
    u2 = t*(a*c-4*b*p*r*rho+2*b*r*r*rho*rho)
    v2 = b*(rho-a)*(c-rho)
    assert rho*w == u2+v2
    assert (rho-1+y)*w+2*v2 == (3*rho-1+y)*w-2*u2
    current = r*b*n+2*b*t*(r*b-p-F(1, 2)*r*t)
    assert current.derivative("rho") == 2*b*(p-r*rho)
    # At rho=B, 2B I = 2B w (p - (p-rB)).
    assert n*(p-(p-r*b)) == r*b*n
    a, da, b, db, h, dh, d2h, s, ds, v = variables("a da b db h dh d2h s ds v")
    kinetic = square(dh*a+h*da-s*b)+square(db+s*h*a)
    potential = (d2h-h*s*s)*h*a*a+2*(2*dh*s+h*ds)*a*b+v*b*b
    boundary = h*dh*a*a+2*h*s*a*b
    deriv = sum(boundary.derivative(name)*rate for name, rate in
                zip(("h", "dh", "a", "s", "b"), (dh, d2h, da, ds, db), strict=True))
    assert kinetic+potential-deriv == square(h*da-2*s*b)+db*db+(v-3*s*s)*b*b
    x, z, c = variables("x z c")
    assert (1-c)*(square(x-z)-c*x*x)+c*z*z == square((1-c)*x-z)


class Bounds:
    def __init__(self, low, high=None):
        self.low = F(low)
        self.high = F(high) if high is not None else self.low
        assert self.low <= self.high

    @staticmethod
    def of(v):
        return v if isinstance(v, Bounds) else Bounds(v)

    def __add__(self, v):
        v = self.of(v)
        return Bounds(self.low+v.low, self.high+v.high)

    __radd__ = __add__

    def __sub__(self, v):
        v = self.of(v)
        return Bounds(self.low-v.high, self.high-v.low)

    def __rsub__(self, v):
        return self.of(v)-self

    def __mul__(self, v):
        v = self.of(v)
        assert self.low > 0 and v.low > 0
        return Bounds(self.low*v.low, self.high*v.high)

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = self.of(v)
        assert self.low > 0 and v.low > 0
        return Bounds(self.low/v.high, self.high/v.low)

    def sqrt(self):
        assert self.low > 0
        scale = 10**30
        a, b = self.low*scale**2, self.high*scale**2
        lo, hi = isqrt(floor(a)), isqrt(floor(b))
        return Bounds(F(lo, scale), F(hi+int(hi*hi < b), scale))

    def store(self):
        lo, hi = floor(self.low*10**9), ceil(self.high*10**9)
        assert 0 < lo < hi
        return lo, hi


def criteria():
    k = Bounds(151566170, 151566898)/2**30
    delta = Bounds(1, 10)/10**7
    a, b, c = 2*k*k, 1-k*k-delta/2, 1-k*k+delta/2
    p = k*(c/b).sqrt()
    h = (a+c)/2
    y = (a*a-a*c+c*c).sqrt()-h
    r = 3*p/(3*h+y)
    row = sum((x.store() for x in (a, b, c, p, y, r)), ())
    assert delta.low > 0 and row[1] < row[2]
    assert row[0] > 39800000 and row[8] > 450000000
    for i, lo, hi in ((2, 980, 981), (6, 141, F("141.3")), (10, 213, 214)):
        assert lo*10**6 < row[i] < row[i+1] < hi*10**6
    return row


def margins(pi):
    a, b, p, r = (F(".0398"), Bounds(".98", ".981"), Bounds(".141", ".1413"),
                  Bounds(".213", ".214"))
    assert F(1, 2)-2*r.high*p.high > F(".439")
    assert p.high-r.low*a < F(".133") and p.low-r.high*b.high > -F(".133")
    assert F(".133")**2/F(".439") < F(".041")
    current = r*b-p
    assert (r*b).high < F(".21")
    assert current.high < F(".07") and current.low-r.high/2 > -F(".07")
    assert F(".07")/F(".439") < F(".21")
    assert 2*a+b.low-1+F(".45")-2*F(".041")-3*F(".21")**2 > F(".295")
    assert F(".295")-4*F(".21")**2*C/(1-C) > F(".005") > 4*C/625
    assert (8*pi.low)**2 > 625 and 4*C > (pi.high/2)**2


def pi_bounds(bits):
    def atan(d):
        total = F(0)
        for i in range(bits):
            term = F((-1)**i, (2*i+1)*d**(2*i+1))
            if abs(term)*2**(bits+8) < 1:
                return Bounds(min(total, total+term), max(total, total+term))
            total += term
        raise ArithmeticError("atan")
    pi = 16*atan(5)-4*atan(239)
    scale = 2**bits
    answer = Bounds(floor(scale*pi.low), ceil(scale*pi.high))/scale
    assert answer.high-answer.low < F(1, 2**128)
    return answer


def sine(x, scale):
    # Positive x in units 1/scale, alternating terms decrease from the start.
    assert 0 < x < 2*scale
    lo = hi = u = v = x
    for i in range(1, 128):
        den = scale**2*(2*i)*(2*i+1)
        u = u*x*x//den
        v = (v*x*x+den-1)//den
        if v < 4:
            return (lo-v, hi) if i % 2 else (lo, hi+v)
        if i % 2:
            lo, hi = lo-v, hi-u
        else:
            lo, hi = lo+u, hi+v
    raise ArithmeticError("sine")


def sin2(fraction, pi, bits):
    exact = {F(1): F(1), F(1, 2): F(1, 2), F(1, 3): F(1, 4)}
    if fraction in exact:
        return Bounds(exact[fraction])
    scale = 2**bits
    arg = pi*fraction/2
    left, right = floor(arg.low*scale), ceil(arg.high*scale)
    assert 2*right < pi.low*scale
    result = Bounds(sine(left, scale)[0], sine(right, scale)[1])/scale
    result = result*result
    assert result.high-result.low < F(1, 2**128)
    return result


def round_gap(low, high):
    lo, hi = floor(low.low*UNIT), ceil(high.high*UNIT)
    if floor(low.high*UNIT) != lo or ceil(high.low*UNIT) != hi:
        return None
    assert 0 < lo <= hi
    return lo, hi


def gaps(bits):
    pi = pi_bounds(bits)
    margins(pi)

    @lru_cache(None)
    def extrema(fraction):
        return 4*C*sin2(fraction, pi, bits), square(pi*fraction)

    rows = []
    for m in range(1, 129):
        parts = [(j, *extrema(F(abs(2*j-m), m))) for j in range(m) if 2*j != m]
        upper = min(x.high for _, _, x in parts)
        winners = [j for j, _, x in parts if x.high == upper]
        first = winners[0]
        if m >= 3:
            if upper >= 4*C or any(x.low <= upper for j, x, _ in parts if j not in winners):
                return None
        else:
            assert len(parts) == 1 and first == 0
        low, high = extrema(F(abs(2*first-m), m))
        scaled = round_gap(low, high)
        calibrated = ((UNIT, UNIT) if m < 3 else
                      round_gap(low/square(pi), high/(4*C)))
        if scaled is None or calibrated is None:
            return None
        assert scaled[0] < scaled[1]
        assert (calibrated[0] == calibrated[1]) == (m <= 2)
        rows.append((m, first, len(winners), m//gcd(m, first), *scaled, *calibrated))
    return rows


def score(rows):
    misses = []
    for m, first, count, order, lo, hi, low, high in rows:
        if (first != (m-1)//2 or count != (1 if m <= 2 else 2)
                or order != (m//2 if m % 4 == 2 else m)):
            misses.append(("phase", m))
        if 2*m <= len(rows):
            other = rows[2*m-1]
            if m % 2:
                assert (lo, hi, low, high) == other[4:]
            else:
                assert lo > other[5]
        if m >= 3 and high >= 8*low:
            misses.append(("width", m))
        threshold = 21 if m % 2 else 40
        if (100*high < UNIT) != (m >= threshold):
            misses.append(("one percent", m))
    return misses


def save(name, fields, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    row = criteria()
    for bits in (160, 224, 320, 512):
        rows = gaps(bits)
        if rows is not None:
            break
    if rows is None:
        raise ArithmeticError("Unresolved gap comparison")
    assert len(rows) == 128 and len(row) == 12
    misses = score(rows)
    header = " ".join(x+s for x in "abcpyr" for s in ("_lo9", "_hi9"))
    save("criteria.csv", header, [row])
    save("gaps.csv", "m first count order j_lo12 j_hi12 ratio_lo12 ratio_hi12", rows)
    print("379 criteria", row)
    print("first upper bounds below .01", [next((m for m, *_, hi in rows
          if m % 2 == parity and 100*hi < UNIT), None) for parity in (1, 0)])
    print("misses", misses)


if __name__ == "__main__":
    main()
