"""Certify a localized measurement and new rate brackets at the dip."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
K = F(151566534, 2**30)
EPS = F(1, 10**6)
BILLION = 10**9


class Poly(dict):
    """Integer coefficients indexed by the powers of k,d,t."""

    def __add__(self, other):
        out = Poly(self)
        for key, c in other.items():
            out[key] = out.get(key, 0)+c
            if not out[key]:
                del out[key]
        return out

    def __neg__(self):
        return Poly({key: -v for key, v in self.items()})

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        out = Poly()
        for (i, j, m), c in self.items():
            for (u, v, n), b in other.items():
                out = out+Poly({(i+u, j+v, m+n): c*b})
        return out

    def __rmul__(self, scale):
        return Poly({key: scale*v for key, v in self.items() if scale*v})

    def dt(self):
        return Poly({(i, j, m-1): m*c for (i, j, m), c in self.items() if m})


def identities():
    k = Poly({(1, 0, 0): 1})
    d = Poly({(0, 1, 0): 1})
    t = Poly({(0, 0, 1): 1})
    one = Poly({(0, 0, 0): 1})
    zero = Poly()
    speed = d*(one-t*t)
    potential = k*k+2*d*speed

    def derivative(pair, envelope):
        # Differentiate after factoring out the rotating phase and optionally sech.
        a, b = pair
        return (speed*a.dt()-k*b-envelope*a,
                speed*b.dt()+k*a-envelope*b)

    q = k, d*t
    acc = derivative(derivative(q, zero), zero)
    assert acc == (-potential*k, -potential*d*t)

    def column(a, b):
        first = derivative((a, b), d*t)
        x, y = derivative(first, d*t)
        dot = k*a+d*t*b
        return -x-potential*a+4*k*dot, -y-potential*b+4*d*t*dot

    r, s, u, v = 4*k*k-d*d, 2*k*d, 6*k*d, 3*d*d
    assert column(one, zero) == (r, u*t)
    assert column(zero, t) == (s, v*t)
    assert r*v-s*u == -3*d*d*d*d
    assert r+v-(one+k*k) == 2*d*d+3*k*k-one


def sqrt(x, bits=160):
    scale = 1 << bits
    y = x*scale**2
    k = isqrt(floor(y))
    return F(k, scale), F(k+int(k*k != y), scale)


def exp(x):
    assert 0 < x < 18
    term = total = F(1)
    for i in range(1, 97):
        term *= x/i
        total += term
    ratio = x/97
    return total, total+term*ratio/(1-ratio)


def transfer():
    k = F(142, 1000)
    d, upper = F(685, 1000), F(686, 1000)
    low, high = F(44, 100), F(46, 100)
    h = F(33, 100)
    left, right = F(151566170, 2**30), F(151566898, 2**30)
    assert F(141, 1000) < left < K < right < k
    assert K-left == right-K < F(4, 10**7)
    assert d*d < (1-3*k*k)/2 and (1-3*F(141, 1000)**2)/2 < upper**2
    assert low*(low+1+k*k) < 3*d**4
    assert high*(high+1) > 3*upper**4
    assert 6*k*upper/(3*d*d+low) < h and 2*(1+h) < 3
    r, s = F(1414, 1000), F(1415, 1000)
    assert r*r < 2 < s*s
    assert 1-k*k-EPS/2 > F(97, 100)
    assert EPS**2/(4*r*(1-k*k+F(97, 100))) < F(1, 10**13)
    assert F(1, 10**13)/(2*r) < F(4, 10**14)
    length = 8*F(22, 7)
    assert length < 26 and exp(d*25)[0] > 25*10**6
    assert exp(s*length/2)[1] < 6*10**7
    assert exp((s-d)*length/2)[1] < 10**4 and exp(d)[0] > F(100, 51)
    assert F(4, 10**14)*6*10**7 == F(24, 10**7)
    root_e = F(2, 10**4)
    e = root_e**2
    main = 18*F(4, 10**14)*10**4
    neighbor = 18*((F(24, 10**7)+10*EPS)*root_e+e+2*e*root_e)
    rest = 9*e*(1+root_e)/(1-e)
    assert main+neighbor+rest < F(12, 10**7)
    assert F(12, 10**7)*sqrt(26)[1] < 7*EPS
    copies = 6*root_e/(1-e)
    assert copies*sqrt(26)[1] < F(7, 1000) and copies < F(1, 100)
    assert sqrt(2*(1+h*h/3)/d)[1]+F(7, 1000) < 2
    assert 1-upper**2/2 > F(3, 4) and r*F(3, 4)-F(7, 1000) > 1
    y_norm = 16*EPS
    assert 7*EPS/low < y_norm
    assert y_norm*(y_norm+7*EPS) < (20*EPS)**2
    assert y_norm**2/25+y_norm*20*EPS < (30*EPS)**2
    beta = F(99, 100)
    assert beta > 30*EPS and 1-y_norm**2 > beta**2
    dk = F(4, 10**7)
    dd = F(32, 100)
    assert 3*k/(2*d) < dd
    assert (2*k*high+18*k*upper**2)/(2*low+1) < 1
    assert (6*(upper+k*dd)+h*(9*k+1))/(3*d*d+low) < 3
    assert length/2*(1+h+dd*(1+2*h))+3 < 28
    assert 7*EPS/beta+dk < 8*EPS and 28*dk*sqrt(26)[1] < 60*EPS
    assert 9/d < 4**2
    gamma = F(1, 2)
    assert high+8*EPS < 1-gamma and gamma**2+4*(low-8*EPS) > 1
    assert s < F(3, 2)
    fixed = F(3, 2)*(F(7, 1000)+60*EPS+y_norm)+16*EPS+F(1, 100)
    assert fixed < F(21, 1000)
    assert 6*F(1, 2**10) < F(3, 100)-F(21, 1000)
    assert F(3, 4)*(1-k*k/2) > 1/r

    c, H, rate, delta = 16+4/gamma, 2**10, F(1, 10), F(1, 2**80)
    assert c == 24 and rate*(rate+gamma) < low-8*EPS
    p = 16*c**3*H**2/rate
    j = p+1
    assert 2*c*H*delta < F(1, 16) and p*delta < c*H
    assert j*delta < F(1, 256) and 3*delta < F(1, 2**31)
    assert (5*j+34)*delta < gamma*rate/4 and c/2**200 <= delta**2


def round_pair(enclosure, rounding):
    for bits in (160, 320, 640):
        a, b = enclosure(bits)
        assert 0 < a <= b
        if rounding(a*BILLION) == rounding(b*BILLION):
            return rounding(a*BILLION)
    raise ArithmeticError("Unresolved rounding")


def spectrum(misses):
    a = 1+K*K
    d2 = (1-3*K*K)/2

    def eigenvalue(bits, sign):
        roots = sqrt(a*a+12*d2*d2, bits)
        return tuple((z-a)/2+sign*8*EPS for z in roots)

    u = round_pair(lambda n: eigenvalue(n, -1), floor)
    v = round_pair(lambda n: eigenvalue(n, 1), ceil)
    assert 0 < u < v
    if v-u >= 17_000:
        misses.append("eigenvalue width")
    for j in range(-6, 7):
        gamma = F(2)**j

        def rate(x, rounding):
            def reciprocal(bits):
                roots = sqrt(gamma**2+4*x, bits)
                return tuple((gamma+z)/(2*x) for z in roots)

            return round_pair(reciprocal, rounding)

        lo = rate(F(v, BILLION), floor)
        hi = rate(F(u, BILLION), ceil)
        old_lo = rate(F(491, 1000), floor)
        old_hi = rate(F(16, 100), ceil)
        assert 0 < old_lo < lo < hi < old_hi
        if (hi-lo)*20_000 >= old_hi-old_lo:
            misses.append(("shrink factor", j))
        if j == -1 and hi-lo >= 100_000:
            misses.append("half damping")
        yield j, u, v, lo, hi


def windows(misses):
    first = {}
    previous = 0
    for radius in range(1, 13):
        threshold = F(3, 100)+6*F(51, 100)**radius
        passed = [j for j in range(1, 17) if F(j, 16)-F(1, 100) > threshold]
        assert previous <= len(passed)
        previous = len(passed)
        for j in passed:
            first.setdefault(j, radius)
        yield radius, threshold, min(passed, default=-1), len(passed)
    for j, radius in ((16, 3), (4, 5), (1, 9)):
        if first.get(j) != radius:
            misses.append(("window", j, first.get(j)))


def save(name, header, data):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    transfer()
    misses = []
    brackets = list(spectrum(misses))
    readings = list(windows(misses))
    assert len(brackets) == 13 and len(readings) == 12
    save("spectrum.csv", "j u9 v9 lower9 upper9", brackets)
    save("windows.csv", "radius threshold first count", readings)
    print("369 half damping", brackets[5], "first passing j", [row[2] for row in readings])
    print("misses", misses)


if __name__ == "__main__":
    main()
