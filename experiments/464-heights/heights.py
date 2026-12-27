"""Certified brightness separation and a family attaining the limiting gap."""

import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 256


class Interval:
    def __init__(self, a, b=None):
        b = a if b is None else b
        assert a <= b and isinstance(a, (int, Q)) and isinstance(b, (int, Q))
        self.lo = Q(floor(a*GRID), GRID)
        self.hi = Q(ceil(b*GRID), GRID)

    def __add__(self, value):
        other = enclosure(value)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, value):
        return self+(-value)

    def __rsub__(self, value):
        return value+(-self)

    def __mul__(self, value):
        other = enclosure(value)
        v = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, value):
        other = enclosure(value)
        assert other.lo > 0
        return self*Interval(1/other.hi, 1/other.lo)

    def square_root(self):
        a, b = [isqrt(floor(x*GRID**2)) for x in (self.lo, self.hi)]
        return Interval(Q(a, GRID), Q(b+1, GRID))

    def display(self):
        a, b = floor(self.lo*10**9), floor(self.hi*10**9)
        assert a == b
        return a

    def classify(self, radius):
        if self.lo > radius:
            return 1
        if self.hi < -radius:
            return -1
        assert self.lo >= -radius and self.hi <= radius
        return 0


def enclosure(x):
    return x if isinstance(x, Interval) else Interval(x)


def atan(q):
    terms = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(69)]
    return Interval(sum(terms[:-1]), sum(terms))


def decay(t):
    assert 0 < t.lo < t.hi < 3
    term = total = Interval(1)
    for j in range(1, 90):
        term = term*(-t)/(2*j)
        last, total = total, total+term
    return Interval(total.lo, last.hi)


def guards():
    k = 400000
    c = Q(1, 64)
    # Taylor displacement and costs on the k^2 scale.
    assert c**2/2+c**3/(6*k) < Q(1, 8000)
    assert Q("1.244")+c**2+Q(".224")/4 < Q("1.31")
    assert Q("2.62") < 3 and Q(1, 128)+Q(1, 4000) < Q(".01")
    assert Q(1, 8000**2*k)+Q("2.62")*c*c/k+c/128 < Q(".001")
    assert 3+Q(".005")*k < 2*k and Q(".005") + Q(".001") < 1
    t = Q(1, 80000)+Q(1, 400000)-Q(1, 480000)
    assert Q("1.242")-81001*t > Q(1, 6)
    assert 2*Q(5, 2)**2/6 > 2
    assert Q(".566")+c < Q(".582") and Q("2.2")-c > Q("2.18")
    # No wrap, mean bounds for each order, and the fixed-profile proof.
    x, y = Q(".7501"), Q(".76")
    assert Q(".75")+Q(".582")/k < x
    assert x-x**3/6+x**5/120 < Q(".683")
    assert min(y-y**3/6, 1-x*x/2) > Q(".684")
    assert Q("1.11")*(1-y*y/6) > 1
    assert Q(k+2, k-2) < Q("1.001")**2
    assert Q("1.001")*Q(".683")+Q("1.35")/k < Q(".684")
    assert Q("1.11")*Q("1.001")*Q(".582") < Q(".65") < Q("2.18")/2
    assert Q(".5")-Q("1.466")/4 > Q(1, 8)
    assert Q("1.244")+Q(1, 6)+Q(2*81001, k) < Q("1.35")**2*Q(k-2, k)
    assert (Q("2.18")/Q("1.11")-Q("1.35"))/Q("1.001") > Q(".61")
    assert (Q(".61")-Q(".582"))/2 == Q(".014")
    assert Q(".56")**2 > Q("1.244")/4
    assert Q(17, k)+Q("2.3")/128 < 1 and Q(".566")*4 < Q("2.3")


def heights():
    R = Q(5, 2)
    pi = 16*atan(5)-4*atan(239)
    root = Interval(5).square_root()
    alpha = (3-root)/2
    time = R*pi*alpha
    A = decay(time)
    B = 1+5*(1-A)/16
    c = -1+17*time/32-3*(1-A)/4
    f = pi/(R*root)
    assert Q(".222") < A.lo <= A.hi < Q(".224")
    assert Q("1.242") < B.lo <= B.hi < Q("1.244")
    assert 0 < c.lo <= c.hi < Q(1, 64)
    assert Q(".56") < f.lo <= f.hi < Q(".566")
    midpoint = B-f*f-c*c
    print("464 limiting gaps, billionths", (midpoint-2*f*c).display(),
          (midpoint+2*f*c).display())
    fib = [0, 1]
    while len(fib) <= 2*51+2:
        fib.append(fib[-1]+fib[-2])

    def guarantee(n, m):
        k, K = n/R, m/R
        return B*(1/k**2-1/K**2)-81001*(1/k**3+1/K**3)

    def first_offset(n):
        lo, hi = 0, n
        assert guarantee(n, 2*n).lo > 0
        while hi-lo > 1:
            d = (hi+lo)//2
            gap = guarantee(n, n+d)
            if gap.lo > 0:
                hi = d
            else:
                assert gap.hi <= 0
                lo = d
        return hi

    def square_phase(n, turns, bound):
        raw = n*alpha-turns
        assert max(abs(raw.lo), abs(raw.hi)) < Q(1, 2)
        q = (n/R)*pi*raw
        assert max(abs(q.lo), abs(q.hi)) < bound
        return (q-c)*(q-c)

    tests, controls, misses = [], [], []
    for j in range(32, 52):
        n = fib[j]
        first = first_offset(n)
        if not 162000 < first < 165000:
            misses.append(("first", j))
        for ell in range(25, 31):
            d = fib[ell]
            m = n+d
            assert 10**6 < n < m < fib[j+1] < 2*n
            value = guarantee(n, m)*Q(n**3, d)
            tests.append([j, ell, n, m, first, value.display()])
            if ell < 27:
                ok = value.hi < 0
            elif ell == 27:
                ok = 0 < value.lo <= value.hi < 3
            else:
                ok = 5 < value.lo <= value.hi < 13
            if not ok:
                misses.append(("gap", j, ell))

        m = 2*fib[2*j]
        assert fib[2*j+1] < m < fib[2*j+2]
        k, K = n/R, m/R
        left = square_phase(n, fib[j-2], Q(".566"))
        right = square_phase(m, 2*fib[2*j-2], Q("2.264"))
        center = B-left-(k/K)**2*(B-right)
        radius = 81001*(1/k+k**2/K**3)
        call = (center-midpoint).classify(radius)
        controls.append([j, n, m, center.display(), (center-radius).display(),
                         -(-center-radius).display(), call])
        if call != (0 if j <= 36 else (-1)**j):
            misses.append(("parity", j))
    assert len(tests) == 120 and len(controls) == 20
    print("464 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guards()
    tests, controls = heights()
    save("tests.csv", "j l n m first gap", tests)
    save("controls.csv", "j n m center low high call", controls)
