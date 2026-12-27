"""489. Verify peak order and detector and clock distortion bounds."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**240
R = Q(5, 2)
MISSES = []


class Bound:
    """Closed intervals on the grid of multiples of 1/W."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        rhs = bound(other)
        return Bound(self.lo+rhs.lo, self.hi+rhs.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        rhs = bound(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (rhs.lo, rhs.hi)]
        return Bound(min(ends)//W, -(-max(ends)//W))

    __rmul__ = __mul__

    def __truediv__(self, other):
        rhs = bound(other)
        if isinstance(other, int) and other > 0:
            return Bound(self.lo//other, -(-self.hi//other))
        if rhs.hi < 0:
            return -self/(-rhs)
        assert rhs.lo > 0
        return self*Bound(W**2//rhs.hi, -(-W**2//rhs.lo))

    def sqrt(self):
        return Bound(isqrt(self.lo*W), isqrt(self.hi*W)+1)

    def between(self, a, b):
        return Q(a)*W < self.lo and self.hi < Q(b)*W

    def down(self, scale=10**12):
        cell = self.lo*scale//W
        assert cell == self.hi*scale//W
        return cell

    def up(self):
        return -(-self).down()


def bound(x):
    if isinstance(x, int):
        return Bound(W*x, W*x)
    if isinstance(x, Bound):
        return x
    val = Q(x)*W
    return Bound(val//1, -(-val//1))


def atan(d):
    assert d**161 > W
    return bound(sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(80)))+Bound(-1, 1)


def exponential(x):
    assert x.between(-4, 4) and 55*4**121*W < factorial(121)
    total = term = bound(1)
    for j in range(1, 121):
        term = term*x/j
        total += term
    return total+Bound(-1, 1)


PI = 16*atan(5)-4*atan(239)


def constants():
    n, M = 10**6, Q("1.001")
    a = Q("2.50001")
    q = a/n
    b, c = Q("3.14"), Q("3.142")
    r = Q(".999998")
    assert PI.between(b, c)
    assert 1-Q(425, 64*n*n) > (R/a)**2
    assert 1+Q("1.5")*q*q < M*M and M**4 < Q("1.5")
    assert 1+2*M**3 < Q("3.01")
    assert 4-64*q*q/6 > Q("3.01")+M/4
    assert 1-8*q*q > Q("3.01")*q
    assert (1+Q("1.5")*q*q)/(1-2*q*q) < 1+4*q*q
    assert 4*q < b/2 and 4*q < b/4
    assert 1+Q("2.55")*M**3 < Q("3.6")*(1-6*M*M*q)
    assert 2*M**3+3*M*M*q*Q("3.6") < Q("2.1")
    assert b-4*q > 3 and (1-8*q*q-Q("3.01")*q)**2 > Q(".99")
    assert Q(".99")/2 > 2*M*(Q(4, 3)+Q("2.1"))*q
    # Peak ordering at the nearly optimal index.
    em = exponential(bound(-1))
    assert r*(2-Q(8, n)) > Q("1.99")
    assert exponential(bound("-.995")).hi < Q(".4")*W
    assert Q(".4")*43*a*a < 260
    assert r*(1-Q(4, n))*em.lo > (Q(".367")+Q(260, n))*W
    assert em.lo*(1-39*q*q) > Q(".3")*W
    assert c/2+4*q < Q("1.6") and (c/2+4*q)*a < 4
    assert 2*M*M+q*M*M/2 < Q("2.01")
    assert (Q(".367")-Q("4.51")/n)*R*n/(n+1) > Q(".45")*Q("2.01")
    # Between detector knots, then convert brightness to angle.
    assert 43/(1-39*q*q) < 44 and c/2+44*q < 2
    assert Q("1.00001") < R/2 and 1/(1-q*q) < 2
    assert 44+2+88*q*q < 47
    assert c/2+8*q < 2
    assert 47*M*M/(1-q) < 50 and M*M/(2*(1-q)) < 2
    assert Q("1.225")**2 > Q("1.5")
    assert (c/2)**2*(Q("3.01")**2+Q("4.235")**2) < 81
    assert 1/(4*r) < Q(".5")
    assert (c/2)**2*50 < 12**2 and (c/2)**2*2 < Q("2.3")**2
    assert 16+18+12+Q(".5") < 47
    assert Q("2.3")**2*70 < (70-47)**2 and 70*a*a < 440
    # First peak and first zero.
    assert c+4*q < 4 and 2*M*(4+Q("2.1")*4) < 25
    assert Q("3.01")*(1+M)+16*q < 7 and 25+6+14 < 50
    assert 1-8*q*q-Q("3.36")*q > 0


def cases():
    u, v = 0, 1
    for j in range(41):
        if j >= 31:
            assert u+1 < v
            yield u
        u, v = v, u+v
    p = 1000003
    assert all(p % j for j in range(2, isqrt(p)+1)) and (p+1) % 2 == 0
    yield p
    yield 10**12


def inverse(n):
    return bound(1)/bound((n/R)**2-Q(17, 16)).sqrt()


def predict(key, x, a, b, err=0):
    a, b = Q(a)+err, Q(b)-err
    if not x.between(a, b):
        assert x.hi < a*W or x.lo > b*W
        MISSES.append(key)


def inspect(n):
    q, h = inverse(n), inverse(n+1)
    d = n*n*(q-h)
    assert d.between("2.49999", "2.50003")
    j = (bound(2)/(PI*q)).down(1)
    assert 1 < j < 2*j < n
    tests = []
    for i, a, b in [(1, "3.926", "3.928"), (j, ".367", ".369"),
                    (2*j, ".270", ".271"), (n, ".077", ".078")]:
        if i == 1:
            center = PI*d/2
            radius = 50*q*d
        else:
            e0 = exponential(-PI*i*q/2)
            e1 = exponential(-PI*i*h/2)
            assert e0.hi < e1.lo and e1.between(0, ".4")
            center = n*(e1-e0)
            radius = Q(260, n)
        low, high = center-radius, center+radius
        predict((n, i, "low"), low, a, b)
        predict((n, i, "high"), high, a, b)
        tests.append((n, i, center.down(), low.down(), high.up()))
        if i == j:
            clock = n*h*(center-Q("264.51")/n)/Q("2.01")
    ratio = exponential(PI*d/2)
    zero = d*d
    x, y = 1-8*q*q-Q("3.36")*q, 1+Q("3.36")*q
    predict((n, "ratio"), ratio, 50, 51, Q((44*q*q*ratio).hi, W))
    predict((n, "clock"), clock, ".45", ".46")
    predict((n, "zero low"), zero*x*x*(1-Q(".8")*h), "6.249", "6.251")
    predict((n, "zero high"), zero*y*y, "6.249", "6.251")
    return tests, (n, ratio.down(), clock.down(), zero.down())


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests, controls = [], []
    for n in cases():
        rows, control = inspect(n)
        tests.extend(rows)
        controls.append(control)
    assert len(tests) == 48 and len(controls) == 12
    save("tests.csv", "n i center low high", tests)
    save("controls.csv", "n ratio clock zero", controls)
    print("489 produced 48 ordered peak comparisons and 12 controls")
    print("Forecast misses", len(MISSES), MISSES)
