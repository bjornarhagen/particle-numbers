"""Enclose two sample tests for the mean of neighboring products."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 1 << 256
SIZES = 400, 1024, 4096, 16384, 65536
SITES = "clean erase2 erase3 apart pair half thirds quarters full".split()


def number(x):
    if isinstance(x, Interval):
        return x
    assert isinstance(x, (int, F))
    return Interval(floor(x*UNIT), ceil(x*UNIT))


class Interval:
    """Integer bounds at 256 fractional bits."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        y = number(other)
        return Interval(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        y = number(other)
        products = self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi
        return Interval(min(products)//UNIT, -(-max(products)//UNIT))

    __rmul__ = __mul__

    def __truediv__(self, n):
        assert isinstance(n, int) and n > 0
        return Interval(self.lo//n, -(-self.hi//n))

    def __lt__(self, other):
        return self.hi < number(other).lo

    def __gt__(self, other):
        return self.lo > number(other).hi

    def overlaps(self, other):
        y = number(other)
        return self.lo <= y.hi and y.lo <= self.hi

    def rounded(self):
        a, b = self.lo*10**12, self.hi*10**12
        n = (a+UNIT//2)//UNIT
        assert n*UNIT-UNIT//2 < a <= b < n*UNIT+UNIT//2
        return n


def atan(q):
    s = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(128))
    return Interval(floor(s*UNIT), ceil((s+F(1, 257*q**257))*UNIT))


PI = 16*atan(5)-4*atan(239)
assert 3 < PI < F(22, 7)


def circular(z):
    assert -8*UNIT <= z.lo <= z.hi <= 8*UNIT
    values = [number(1), number(0)]
    term = number(1)
    for k in range(1, 161):
        term = term*z/k
        values[k % 2] += -term if k % 4 > 1 else term
    tail = ceil(F(8**161*UNIT, factorial(161)))
    error = Interval(-tail, tail)
    return values[0]+error, values[1]+error


@lru_cache(None)
def direction(turns):
    return circular(2*PI*turns)


def times(z, v):
    x, y = z
    p, q = v
    return x*p-y*q, y*p+x*q


def conjugate(z):
    return z[0], -z[1]


def cube_tick(x, scale):
    assert x >= 0
    target = x*scale**3
    low, high = 0, 1
    while high**3 <= target:
        low, high = high, 2*high
    while high-low > 1:
        mid = (high+low)//2
        if mid**3 <= target:
            low = mid
        else:
            high = mid
    assert low**3 <= target < (low+1)**3
    return low


def flat_length():
    epsilon = F(1, 2**120)
    h2 = 1+epsilon**2
    length2 = epsilon**2/h2
    assert length2*h2 == epsilon**2
    assert ((1-epsilon**2)*epsilon)**2 < length2 < epsilon**2
    return epsilon, length2


def changes(test):
    if test == "apart":
        return F(1, 3), 0, F(2, 3)
    if test == "pair":
        return F(1, 3), F(2, 3), 0
    z = {"half": F(1, 2), "thirds": F(2, 3), "quarters": F(3, 4),
         "full": F(1)}.get(test, F(0))
    return z/4, z/2, 3*z/4


def sites(J, test):
    epsilon, length2 = flat_length()
    zeros = {"erase2": 2, "erase3": 3}.get(test, 0)
    outputs = []
    for n, sign in ((3, 1), (4, -1)):
        # The nonzero lengths divide out before each neighbor product.
        arrows = {j: direction(F(n*j, J)) for j in range(-1, 4)}
        erased = []
        for j, change in enumerate(changes(test)):
            measured2 = 0 if j < zeros else length2
            if not measured2:
                erased.append(j)
                arrows[j] = direction(0)
                assert length2 < (2*epsilon)**2
            else:
                assert measured2 > 0 and 4*length2 < (2*epsilon)**2
                arrows[j] = times(arrows[j], direction(sign*change))
        assert erased == list(range(zeros))
        c, s = direction(F(n, J))
        x, y = (J-4)*c, (J-4)*s
        for j in range(-1, 3):
            re, im = times(conjugate(arrows[j]), arrows[j+1])
            x += re
            y += im
        if n == 3 and test in ("apart", "pair"):
            imag = times((x, y), (c, -s))[1]
            if test == "apart":
                assert imag.overlaps(0)
            else:
                assert imag > 0 and (4*imag*imag).overlaps(27)
        outputs.append(times((x, y), direction(F(-7, 2*J))))
    (x, y), (p, q) = outputs
    assert x > 0 and p > 0 and y*q < 0
    if not zeros:
        assert x.overlaps(p) and y.overlaps(-q)
    if test == "clean":
        assert y < 0
    if test == "full":
        assert y > 0
    return (J, test, zeros, *(v.rounded() for v in (x, y, p, q))), y > 0


def raw_bounds(J, k, K):
    delta = F(1, 4)
    half = F(1, 2)
    root = isqrt(J)
    assert root*root == J
    nu = F(2, 5*root)
    extra = 2*K/J
    t = 2*PI*(half+delta)
    lower = 2*PI*(half-delta-extra*(half+delta))-t*t*t*(1+extra)/(6*J*J)
    loss = 2*nu*(K+2*PI*delta)+2*PI*nu*(1+K)+J*nu**2
    if (J, k) == (400, 8):
        assert lower > F(149, 100) and loss < F(88, 100)
    assert lower > loss
    # Unit samples. The four different errors add to zero.
    assert J % 4 == 0 and J*F(2, root)**2 == 4
    rotation = direction(F(-1, 2*J))
    x, y = times((J, 4), rotation)
    p, q = times((J, -4), conjugate(rotation))
    assert x.overlaps(p) and y.overlaps(-q) and y > 0 > q
    assert J*rotation[1] < 0
    return lower-loss, y


def rate(J, k, slope):
    B = max(F(0), 1-slope*F(J-2, J))
    f3 = min(B**3, B**2/J)
    assert (B == 0) == (k >= 8)
    if k == 6:
        assert B**3 == B**2/J
    if slope < 1:
        m = max(8, floor(B*J/6))
        assert m >= 8 and 3*m <= J
        g = 1-slope
        Q = F(1) if slope <= F(1, 2) else (4*g+B+F(5*(3*m-1), J))/(1+2*g)
        assert 0 < Q <= 70*B
        u3 = F(8, m)
        cost3 = Q**3*u3
        low = cube_tick(u3, UNIT)
        u = Interval(low, low+1)
        c, s = circular(u)
        x = J-3*m+m*(2*c+circular(2*u)[0])
        y = 2*m*s*(1-c)
    else:
        m = 0
        cost3 = (10*B/(1+2*B))**3
        if B == 0:
            epsilon, length2 = flat_length()
            assert 4*length2 < (2*epsilon)**2
        x, y = number(J-4), number(4)
    assert 0 <= cost3 <= 400**3*f3
    c, s = direction(F(1, 2*J))
    assert c > 0 and c*y > J*s
    margin = y*c-x*s
    assert margin > 0
    raw, quad = raw_bounds(J, k, slope*PI)
    safe = cube_tick(f3/1000**3, 10**15)
    cost = cube_tick(cost3, 10**15)
    cost += int(cost**3 < cost3*10**45)
    assert (cost-1)**3 < cost3*10**45 <= cost**3
    line = (J, k, slope.numerator, slope.denominator, B.numerator, B.denominator,
            safe, cost, m, margin.rounded(), raw.rounded(), quad.rounded())
    return line, (cost3/f3 if f3 else None), J**3*f3


def compute():
    readings, rates, forecasts = [], [], {}
    last = None
    for J in SIZES:
        for test in SITES:
            row, positive = sites(J, test)
            readings.append(row)
            forecasts["rotation", J, test] = positive == (test in ("quarters", "full"))
        boundary = F(J, J-2)
        levels = (F(0), F(1, 2), F(3, 4), 1-F(2, J), 1-F(1, J**2), F(1),
                  F(J-1, J-2), boundary-F(1, J**2), boundary, 1+F(4, J))
        assert all(a < b for a, b in zip(levels, levels[1:]))
        ratios, scaled = [], []
        for k, value in enumerate(levels):
            line, ratio, normalized = rate(J, k, value)
            rates.append(line)
            ratios.append(ratio)
            scaled.append(normalized)
        forecasts["peak", J] = (max(ratios[:4]+ratios[5:8]) < ratios[4]
                                 and 70**3 < ratios[4] < 75**3)
        forecasts["fifty", J] = ratios[3] < 50**3 if J == 400 else ratios[3] > 50**3
        if last:
            for k in (5, 6):
                forecasts["increase", J, k] = last[0][k] < ratios[k]
            forecasts["decay", J] = last[1][7] > scaled[7]
        last = ratios, scaled
    assert len(readings) == 45 and len(rates) == 50
    return readings, rates, [key for key, passed in forecasts.items() if not passed]


def save(name, columns, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as table:
        writer = csv.writer(table, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)
    print("436", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, limits, misses = compute()
    save("sites.csv", "J test zeros rx3_12 iy3_12 rx4_12 iy4_12", tests)
    save("rates.csv", "J k kn kd bn bd safe15 cost15 m margin12 raw12 quad12", limits)
    print("Forecast misses", misses)
