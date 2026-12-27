"""486. Direct detector, quadratic correction and ambiguity bounds."""
import csv
from fractions import Fraction as Q
from math import isqrt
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


PI = 16*atan(5)-4*atan(239)
A = PI/4
BETA = (3*A-1)/PI
V = Q(5, 4)
GAIN = Q(7, 3)
COUNTS = (10**6, 1346269, 102334155, 10**12, 10**18)


def p3(x, y):
    return (2*V**2-Q(1, 4))*x*x+(6*A+1)*V*x*y+(6*A*A-3*A/2-1)*y*y


def p4(x, y):
    return -8*V**2*x*x+12*V*(1-A)*x*y+(4*A*A+8*A-4)*y*y


def constants():
    n, M = 10**6, Q("1.001")
    nh = Q("2.50001")
    h = nh/n
    assert Q(".015")*(1+M)/(1-Q(".015")/n**2) < Q(".05")
    assert Q(".125")*R/(n/R) < Q(".5")
    assert nh**2*(Q(".16")-Q("1.09")/n**2) > 1
    assert Q("1.05")**2+Q(".5") < Q("1.61")
    assert 1+Q("1.61")*h*h < M < M*M
    assert Q(".16")**2 < Q(".400001")**2*(Q(".16")-Q(1, n*n))
    assert nh*Q(".400001") < Q("1.00001")
    assert R/(1+Q("1.00001")/n) > Q("2.4999")
    assert nh*Q("1.00001") < Q("2.5001")
    assert Q(".5")*(1+Q("1.00001")/n) < Q(".6")
    assert V+4*M**3 < Q("5.3")*(1-6*M*M*h)
    assert 2*M*Q("5.3")*Q("2.5001") < 27
    assert 27*(n+1)**2 < 28*n**2
    assert A.between(".785", ".786") and BETA.between(0, ".44")
    assert Q(".8")*(2*M**3+3*M*M*h*Q("5.3")) < 2
    assert 4*M+V*Q("2.12")+Q(".4")*V < 8
    # Early shape and derivative estimates.
    l = Q("1.05")
    G = Q("1.625")
    assert l+4*h*M**3 < Q("1.06")
    assert 4*(3*M*M*Q("1.06")+Q("2.4")) < 23
    assert 1+l*h+G*h*h < Q("1.005")
    cost = Q("2.01")*23+2*l*G+G*G*h
    u = Q("2.4")
    assert cost+u**3/6+l*u**2/2+(l*l+2*G)*u < 70
    assert 2*Q("1.06")*(1+M)+u+Q(".6")*M*M < 8
    assert l+u == Q("3.45") and 2*l+Q(".6")+u == Q("5.1")
    assert 4*l+Q("1.2")+2*u == Q("10.2")
    assert Q(15, 8)+Q(3, 8) <= Q("2.25")
    assert l*l+2*G+l*u+u*u/2 < 10
    assert l*l+2*(G+Q("2.25"))+Q("1.2")*l*Q("4.5")+Q(".36")*12 < 19
    # Event, propagation to later samples and the timing budget.
    assert V+Q(".4")*(Q(".786")-1)/2 < Q("1.21")
    assert 10+Q("1.21")*Q("5.1") < 17 and Q("1.21")+17*h < Q("1.22")
    for j in (1, 3, 4):
        L = j*Q("1.22")
        error = 70+4*L**3/6+17*j*Q("5.1")+L*L*Q("5.1")+19*L
        if j != 1:
            error += j*j*(2*Q("1.21")*17+17**2*h)
        assert error < (200 if j == 1 else 1400)
    e = Q(".008")
    assert Q(".05")/R**2 == e and Q(".01")/R**3 == Q(".00064")
    assert Q("3.45")*h+(10+70*h+e)*h*h < Q(".00002")
    assert 1-Q(".02")**2/2-8*h > Q(".99") and 1+8*h < M
    assert (200*h+e)/Q(".99") < Q(".0086")
    assert 1400*h+e+M*(4*Q(".0086")+Q(".00064")) < Q(".05")
    assert 1400+4*200*M/Q(".99") < 2300
    assert (2300*h+Q(".001"))*nh**2 < Q(".05")
    # Polynomial bounds and inversion.
    assert p3(bound(1), bound(".6")).between(0, 10)
    assert p4(bound(1), bound(".6")).between("-12.5", 0)
    assert Q("10.05")+Q(".44")*Q("12.55") < 2*V*Q("6.3")
    assert PI.lo*4 > W*Q("12.55")
    assert Q("6.3")*h < Q(".001")
    x, y = bound("1.001"), bound(".601")
    assert (2*(2*V**2-Q(".25"))*x+(6*A+1)*V*y).between(0, 13)
    assert ((6*A+1)*V*x+2*(6*A*A-3*A/2-1)*y).between(0, 13)
    assert (16*V*V*x+12*V*(1-A)*y).between(0, 27)
    assert (12*V*(1-A)*x+2*(4*A*A+8*A-4)*y).between(0, 9)
    variation = (13+Q(".44")*27)*Q("6.3")+(13+Q(".44")*9)*4
    assert variation/(2*V) < 91
    limit = Q(".0291")
    assert Q(".05")*Q("1.44")/(2*V)+91*h < limit
    assert R*(limit/(1-limit*h)+Q("1.09")*h) < Q(".074")


def predict(key, x, a, b, err=0):
    a, b = Q(a)+err, Q(b)-err
    if not x.between(a, b):
        assert x.hi < a*W or x.lo > b*W
        MISSES.append(key)


def inverse(n, sigma):
    return bound(1)/bound((n/R)**2-1-sigma**2/4).sqrt()


def test(n, c, b):
    sigma = Q(c, 10)
    h = inverse(n, sigma)
    z = sigma*h
    err = Q(b, 1000)*h*h
    raw3 = GAIN*(Q(1, 2)-2*V*h-(3*A-1)*z+p3(h, z)+err)
    raw4 = GAIN*(1-PI*z+p4(h, z)-err)
    d3, d4 = Q(1, 2)-raw3/GAIN, 1-raw4/GAIN
    x, y = (d3-BETA*d4)/(2*V), d4/PI
    estimate = x+(p3(x, y)-BETA*p4(x, y))/(2*V)
    shift = bound(R)/estimate-n
    omit = bound(R)/x-n
    call = n+(shift+Q(1, 2)).down(1)
    naive = n+(omit+Q(1, 2)).down(1)
    predict((n, c, b, "shift"), shift, 0 if b == 1 else "-.0025",
            0 if b == -1 else ".0025")
    if call != n or naive != n+6+c:
        MISSES.append((n, c, b, call, naive))
    return n, c, b, shift.down(10**9), omit.down(10**9), call, naive


def control(n):
    s = bound((((n+1)/R)**2-1)/((n/R)**2-1)).sqrt()
    h = inverse(n, Q(1, 2))
    rate = n*(s-1)
    delta = n*n*(h-h/s)
    early = V*delta
    cap = 2*Q("1.001")*Q("5.3")*delta
    predict((n, "rate"), rate, ".99999", "1.00001")
    predict((n, "early"), early, "3.124", "3.126", Q((8*h*delta).hi, W))
    predict((n, "cap"), cap, 26, 27)
    bits = (100*n**3-1).bit_length()
    assert Q(1, 2**bits) <= Q(".01")/n**3 < Q(2, 2**bits)
    if (n == 10**6 and bits != 67) or (n == 10**18 and bits <= 180):
        MISSES.append((n, "bits", bits))
    return n, rate.down(), early.down(), cap.up(), bits


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests = [test(n, c, b) for n in COUNTS for c in (4, 5, 6) for b in (-1, 0, 1)]
    controls = [control(n) for n in COUNTS]
    assert len(tests) == 45 and len(controls) == 5
    save("tests.csv", "n c b shift omit call naive", tests)
    save("controls.csv", "n rate early cap bits", controls)
    print("486 produced 45 recovered counts and five clock controls")
    print("Forecast misses", len(MISSES), MISSES)
