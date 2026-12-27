"""483. Direct enclosures of aligned and offset pure-wave clocks."""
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

    def __abs__(self):
        assert self.lo > 0 or self.hi < 0
        return self if self.lo > 0 else -self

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
    assert x.between(-2, 0) and 2**121*W < factorial(121)
    total = term = bound(1)
    for j in range(1, 121):
        term = term*x/j
        total += term
    return total+Bound(-1, 1)


def trig(x):
    # Real and imaginary parts of Taylor through degree 116.
    assert x.between(-4, 4) and 4**117*W < factorial(117)
    re, im = bound(1), bound(0)
    for j in range(116, 0, -1):
        re, im = 1-x*im/j, x*re/j
    return re+Bound(-1, 1), im+Bound(-1, 1)


PI = 16*atan(5)-4*atan(239)

def constants():
    n, M = 10**6, Q("1.001")
    a, b = Q("2.50001"), Q(".400001")
    lo, hi = Q("2.49999"), Q("2.50003")
    q = a/n
    assert PI.between("3.1415", "3.1416")
    e = Q("2.71828")
    assert (bound(1)/exponential(bound(-1))).between(e, "2.71829")
    square = 1-Q(425, 64*n*n)
    assert R**2 < a*a*square and 1 < b*b*R**2*square
    assert R*n/(n+1) > lo and a*a*b < hi
    assert Q(n, n+1) > Q(".999998") and a*b < Q("1.00001")
    assert 1+Q("1.5")*q*q < M*M
    assert 1+2*M**3 < Q("3.01") and Q("3.01")*a < 8
    assert (M+1)*Q("3.01") < Q("6.03") and Q("6.03")*a < 16
    assert 2+4/e**2 < Q("2.55")
    D = (1+Q("2.55")*M**3)/(1-6*M*M*q)
    assert D < Q("3.6") and 2*M*D*hi < 18
    nr = Q("1.00001")
    assert nr*(1+Q("1.5")*q*q)/(e*(1-nr/n))+Q(18, n) < Q(".368")
    assert Q("1.6")*(2*M**3+3*M**2*q*D) < 4
    assert 8*M+Q("6.02") < 15
    assert Q(".8")*(1+15*q) < 1 and Q(".64")*M*M < 1 and Q(".8")*Q("6.03") < 5
    assert hi*(Q("1.8")+22*q) < Q("4.51")
    assert lo*(1+Q("3.1415")/16-22*q) > Q("2.99")
    # Peak bounds and converse.
    assert 6*M*M*Q("3.01")+Q(".25") < 19
    assert Q("40.5")*a*a < 260 and 39*q*q*Q(".368")*n < 1
    assert Q("3.1416")*a < 8*Q(".99")
    assert exponential(bound("-1.565")).lo > W//5
    assert (3-Q(16, n))*Q(".05") > Q(".04")
    x = Q(".02")
    assert x-x**3/6 > Q(".019")
    assert Q(".2")*(Q(".019")-Q(8, n))**2-Q(8, n)**2 > Q(".00006")
    assert Q(".1")+Q("1.01")*8/n < Q(".101")
    assert exponential(bound("-.0505")).lo > Q(".95")*W
    assert Q(".84")*Q(".475")-Q(260, n) > Q(".368")
    assert (2*Q(".396")-Q(".05"))*R == Q("1.855")
    assert (3-Q(8, n))*Q("1.855")-1 > Q("4.56")
    assert Q(".456")-Q(260, n) > Q(".368")
    assert (Q("1.01")*b+Q(".05"))*a < Q("1.15")
    assert 1+3*Q("1.15") < Q("4.5")
    assert 1/R+b/10+Q(".15") < Q(".6")
    assert (Q(".368")+Q("2.25")*M*M)/Q(".2")+32 < 50
    assert 1-Q(".6")**2/6 == Q(".94")
    assert Q(50)/Q(".94") < 54 and 54+4*Q(".05") < 55
    bound_min = exponential(bound(-1-R/n))*(2-(8+55*R)/n)/2-Q(260, n)
    assert bound_min.lo > Q(".367")*W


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


def aligned(n, q, h):
    r = h/q
    rate = n*(1-r)
    inside = n*n*(q-h)
    early = inside*(1+PI/16)
    l = (bound(2)/(PI*q)).down(1)
    T = PI*l*q
    assert T.between(2-Q(8, n), 2)
    late = n*(exponential(-r*T/2)-exponential(-T/2))
    cap = rate*(1+Q("1.5")*q*q)*exponential(bound(-1))/r+Q(18, n)
    scale = Q((inside*q).hi, W)
    predict((n, "rate"), rate, ".999998", "1.00001")
    predict((n, "inside"), inside, "2.499", "2.501", 15*scale)
    predict((n, "early"), early, "2.990", "2.992", 22*scale)
    predict((n, "late"), late, ".3678", ".3679", Q(19, n))
    predict((n, "cap"), cap, ".36787", ".368")
    return n, l, rate.down(), inside.down(), early.down(), late.down(), cap.up()


def shifted(n, b, q, h):
    j = n//4
    t = PI*q*j
    beta, gamma = PI*q/4, PI*h/4
    assert beta.between(0, ".1") and gamma.between(0, ".1")
    rho = 1-Q(b, 2*n)
    x, y = t+beta, rho*t+gamma
    c = trig(x/q-PI*j)[0]
    d = trig(y/h-PI*j)[0]
    gap = exponential(-x/2)*c*c-exponential(-y/2)*d*d
    a, z = (".187", ".188") if b in (0, 4) else (".132", ".133")
    predict((n, b, "time"), t, "1.96", "1.97")
    predict((n, b, "gap"), gap if b < 2 else -gap, a, z, Q(32, n))
    return n, b, t.down(), gap.down()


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
        q, h = inverse(n), inverse(n+1)
        tests.append(aligned(n, q, h))
        controls.extend(shifted(n, b, q, h) for b in (0, 1, 3, 4))
    assert len(tests) == 12 and len(controls) == 48
    save("tests.csv", "n l rate inside early late cap", tests)
    save("controls.csv", "n b time gap", controls)
    print("483 produced 12 aligned and 48 offset comparisons")
    print("Forecast misses", len(MISSES), MISSES)
