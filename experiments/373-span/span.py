"""Certify the two-field span and the sharp local velocity thresholds."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
ROOT_SCALE = 10**12
T_SCALE = 10**15
LEFT, RIGHT = F("12.566370614"), F("12.566370615")


class Poly(dict):
    """Rational coefficients at powers of A, B, rho and y."""

    @staticmethod
    def cast(x):
        if isinstance(x, Poly):
            return x
        return Poly({(0, 0, 0, 0): F(x)}) if x else Poly()

    def __add__(self, other):
        out = Poly(self)
        for k, c in self.cast(other).items():
            out[k] = out.get(k, 0)+c
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -c for k, c in self.items()})

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        out = Poly()
        for a, c in self.items():
            for b, d in self.cast(other).items():
                key = tuple(x+y for x, y in zip(a, b, strict=True))
                out = out+Poly({key: c*d})
        return out

    __rmul__ = __mul__

    def __truediv__(self, scale):
        return self*F(1, scale)


def identities():
    a, b, x, y = [Poly({tuple(int(i == j) for j in range(4)): F(1)})
                  for i in range(4)]
    c = 2-a-b
    h, d = (a+b)/2, (b-a)/2
    f2 = c-x
    speed2 = x*x-2*x+a*b+a*c+b*c  # twice the squared speed
    assert speed2-a*b == f2*(2*h-x)
    g = (c-a)*(c-b)
    assert g == 2*c*(c-1)+a*b
    inverse = (x-a)*(b-x)-f2*(x-h)
    assert inverse == (3*c/2-1)*f2-g
    # MV, then f³ MW in the basis Q,T. Remove j/C from its Q coefficient.
    assert (x+h)*f2+speed2-a*b == 3*h*f2
    t_part = -2*(c-1)*x-a*b
    q_part = -2*(c-1)*c-speed2-t_part
    assert t_part == 2*(c-1)*f2-g and q_part == -f2*f2
    assert t_part-inverse == -h*f2
    assert -2*f2*f2+q_part == -3*f2*f2
    assert 3*h-h == 2*h and -3*h*h+3*a*b == -3*d*d
    # Reduce y² once in each identity. u represents 2jr.
    u = h-y
    relation = y*y+2*h*y-3*d*d
    assert u*(3*h+y)-3*a*b == -relation
    assert -3*h*u+3*a*b-y*u == relation
    assert -u+h == y
    assert -3*h*u+3*a*b == y*u+relation
    assert u-h == -y
    # Density coefficients of r², rj and 1, multiplied by 2C.
    delta, t = c-b, b-x
    assert 2*c*x*f2 == 2*c*(delta*b+(b-delta)*t-t*t)
    assert -4*f2 == -4*delta-4*t
    assert c*(2*h-x)-a*b == delta*a+c*t


class Interval:
    def __init__(self, low, high=None):
        self.lo = F(low)
        self.hi = F(high) if high is not None else self.lo
        assert self.lo <= self.hi

    @staticmethod
    def cast(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, other):
        x = self.cast(other)
        return Interval(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        x = self.cast(other)
        assert self.lo >= 0 and x.lo >= 0
        return Interval(self.lo*x.lo, self.hi*x.hi)

    __rmul__ = __mul__

    def __truediv__(self, other):
        x = self.cast(other)
        assert self.lo >= 0 and x.lo > 0
        return Interval(self.lo/x.hi, self.hi/x.lo)

    def __rtruediv__(self, other):
        return self.cast(other)/self

    def sqrt(self):
        bottom, top = self.lo*ROOT_SCALE**2, self.hi*ROOT_SCALE**2
        lo, hi = isqrt(floor(bottom)), isqrt(floor(top))
        return Interval(F(lo, ROOT_SCALE), F(hi+int(hi*hi != top), ROOT_SCALE))

    def pair(self, digits):
        return floor(10**digits*self.lo), ceil(10**digits*self.hi)


def roots(misses):
    k = Interval(F(151566170, 2**30), F(151566898, 2**30))
    delta = Interval(F(1, 10**7), F(1, 10**6))
    a = 2*k*k
    b = 1-k*k-delta/2
    c = 1-k*k+delta/2
    g, m = b-a, 1-3*k*k
    h, d = 1-c/2, g/2
    j = (a*b*c/2).sqrt()
    assert 0 < g.lo < g.hi < 1 and 0 < m.lo < m.hi < 1
    assert 0 < delta.lo < delta.hi < b.lo
    assert (LEFT/4)**2/(6*10**7) > delta.lo
    y = (h*h+3*d*d).sqrt()-h
    r = 3*j/(c*(3*h+y))
    gamma = F(1, 2)
    rate = (gamma+(gamma*gamma+4*y).sqrt())/(2*y)
    slope = c*(3*h+y)/(2*j)
    weight = 1+y/2
    diff = slope*slope-weight
    assert diff.lo > 0
    denom = slope+diff.sqrt()
    first, second = 1/denom, denom/weight
    pairs = [x.pair(9) for x in (y, rate, first, second)]
    old = [(450798566, 450814567), (2143807712, 2143859036),
           (71681000, 71751000), (11373552000, 11384579000)]
    for i, ((lo, hi), (l, u), limit) in enumerate(
            zip(pairs, old, (3000, 10000, 2000, 200000), strict=True)):
        assert 0 < l < lo < hi < u
        if hi-lo >= limit:
            misses.append(("width", i+1))
    test = F(182, 16)*10**9
    decision = 0
    if pairs[2][1] < test < pairs[3][0]:
        decision = -1
    if test < pairs[2][0] or test > pairs[3][1]:
        decision = 1
    if decision != -1:
        misses.append(("slope", decision))
    row = (*sum(pairs, ()), decision)
    shift = r-j/(b*c)
    assert shift.lo > 0
    n = delta*b*shift*shift
    u = r*r*(b-delta)-2*r*j/c+F(1, 2)
    v = r*r
    assert n.lo > 0 and u.lo > 2*v.hi > 0 and v.lo > 0
    return row, (g, m, delta, n, u, v)


def atan(x):
    total, power = F(0), x
    for i in range(64):
        total += power/(2*i+1)
        power *= -x*x
    assert 0 < power/129 < F(1, 2**180)
    return Interval(total, total+power/129)


def half_length():
    length = 16*(4*atan(F(1, 5))-atan(F(1, 239)))
    assert LEFT < length.lo < length.hi < RIGHT


def tanh(x):
    if x == 0:
        return Interval(0)
    arg = 2*x
    assert 0 < arg < 18
    term = total = F(1)
    for i in range(1, 513):
        term *= arg/i
        total += term
        if i < 160 or i % 32:
            continue
        ratio = arg/(i+1)
        tail = term*ratio/(1-ratio)
        assert tail < F(1, 2**160)
        lower = 1-2/(total+1)
        upper = 1-2/(total+tail+1)
        n = floor(lower*T_SCALE)
        if n < lower*T_SCALE and upper*T_SCALE < n+1:
            return Interval(F(n, T_SCALE), F(n+1, T_SCALE))
    raise ArithmeticError("Unresolved tanh")


def primitives(a, start, stop):
    def fourth(t):
        return t-t**3/3

    y = tanh(a*start)
    second = (stop-y)/a
    fourth_power = Interval((fourth(stop.lo)-fourth(y.hi))/a,
                            (fourth(stop.hi)-fourth(y.lo))/a)
    assert fourth_power.lo > 0 and second.lo > 0
    return second, fourth_power


def integrals(parameters):
    g, m, delta, n, u, v = parameters
    q, h = (m/2).sqrt().hi, (g/2).sqrt().lo
    ends = {a: Interval(tanh(a*LEFT).lo, tanh(a*RIGHT).hi) for a in (q, h)}
    data = []
    for radius in range(13):
        i2, i4 = primitives(q, radius, ends[q])
        j2, j4 = primitives(h, radius, ends[h])
        low = u.lo*m.lo*i2.lo-v.hi*m.lo**2*i4.hi-u.lo*delta.hi*(RIGHT-radius)/2
        high = u.hi*g.hi*j2.hi-v.lo*g.hi**2*j4.lo
        bound = Interval(n.lo*(LEFT-radius)+max(0, low),
                         n.hi*(RIGHT-radius)+high)
        assert 0 < bound.lo < bound.hi
        data.append(bound)
    return data


def windows(parameters, misses):
    eta = F(1, 100)
    factor = Interval(1-eta*eta).sqrt()
    area = integrals(parameters)

    def kappa(d):
        return eta*Interval(1-d*d).sqrt()+d*factor

    for radius in range(1, 13):
        d = (area[radius]/area[0]).sqrt()
        assert d.hi*d.hi+eta**2 < 1
        reading = d+eta
        prior = Interval(kappa(d.lo).lo, kappa(d.hi).hi)
        fields = [x.pair(6) for x in (d, reading, prior)]
        for lo, hi in fields:
            assert 0 < lo < hi < 10**6
        if radius == 1:
            assert fields[0][1]+20000 < 10**6
            if fields[2][1] >= fields[1][0]:
                misses.append("overlap")
        for name, (lo, hi) in zip(("reading", "prior"), fields[1:], strict=True):
            if radius in (1, 3) and hi >= {1: 700000, 3: 200000}[radius]:
                misses.append((name, radius))
            if (radius < 8 and lo <= 20000) or (radius == 8 and hi >= 20000):
                misses.append(("first below .02", name, radius))
        yield (radius, *sum(fields, ()))


def save(name, fields, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    half_length()
    misses = []
    row, parameters = roots(misses)
    rates = [row]
    readings = list(windows(parameters, misses))
    assert len(rates) == 1 and len(readings) == 12
    save("roots.csv", "y_lo9 y_hi9 rate_lo9 rate_hi9 z1_lo9 z1_hi9 z2_lo9 z2_hi9 decision", rates)
    save("windows.csv", "radius d_lo6 d_hi6 read_lo6 read_hi6 prior_lo6 prior_hi6", readings)
    print("373 roots", row, "first window", readings[0])
    print("misses", misses)


if __name__ == "__main__":
    main()
