"""491. Enclose both physical tolerances using direct peak times."""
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


T = R*PI
A = T/2
X = exponential(-A)*exponential(-A)
B = Q("1.25")-5*X/16
COUNTS = [256, 377, 610, 1000, 5000, 100003, 10**6, 1346269, 10**12]


def constants():
    assert PI.between("3.1415", "3.142")
    assert X.between(".000388", ".000389")
    lo, hi = Q("3.1415"), Q("3.142")
    x = Q(16, 47)
    M = 1+3*x/2
    assert M-x*M*M/2 > Q("1.11")
    assert Q("1.11")/(1+Q("1.11")*x) > Q(".80")
    assert (M-Q(".571")*x*M*M/2)/(1+x/16) > Q("1.26")
    assert Q(".583")**2 < x < Q(".5835")**2
    assert 1+Q(".48")**2*x+Q(".96") < 1+Q(17, 16)
    assert lo/2-Q("1.5")*Q(".584") > Q(".69")
    assert R*Q(".69")/(1+Q(".69")*Q(".584")) > Q(".5")
    assert Q(".583")*27/2 > Q("7.87")
    assert (exponential(bound("-3.935"))*exponential(bound("-3.935"))).hi < W//1000
    assert Q(".8")*(Q(".75")*Q(".999")/Q(".5835")-Q("1.001")*Q(9, 32)) > Q(".79")
    assert hi*(9*Q(".5835")-5)-Q("1.13")*x-Q(".79")*Q(".583")**3 < Q(".25")
    assert (Q("1.26")*exponential(bound("-.125"))).lo > Q("1.1")*W
    H = Q(".462")
    assert 1+Q("1.5")*H*H < Q("1.321")
    assert (Q("1.5")-Q("1.321")**2/2-Q(1, 16))/(1+H*H/16) > Q(".55")
    assert 6*Q(".55")*Q(".461")**2 > Q(".5")
    assert hi*R*Q(17, 16)-Q("1.17") < Q("7.18")
    assert R*(lo/2-(Q("3.59")-Q(".55"))*Q(".385")) > Q(".5")
    # Energy, phase integral and time comparison through the marker.
    H = Q(".01")
    M = 1+3*H**2/2
    assert H**2*((256/R)**2-Q(17, 16)) > 1
    assert R*(1+17*H*H/32) < Q("2.50014")
    for p, error in ((2, Q(".61")), (4, Q(".64"))):
        assert Q(9, 16)+H*M+2*(M**(p//2)-1)/H < error
    assert 2*hi+(hi*R*Q(17, 16)+Q("1.25")+2*M)*H < Q("6.41")
    E = Q(".00041")
    assert (X*exponential(bound("0.0321"))).hi < E*W
    assert E*Q("6.41")/2 < Q(".0014")
    assert Q(65, 192) < Q(".34")
    assert Q(".61")+Q(".34")*H+Q(".75")*Q(".0014") < Q(".62")
    assert M*M-1 < Q("3.01")*H**2
    assert (Q(".16")+Q(".0014")*Q(5, 16)
            + (Q("1.5")/16+E*Q("3.01")/2)*H < Q(".17"))
    assert 1/(1-Q("3.21")*H) < Q("1.034")
    assert Q("1.034")*(Q(".17")+Q(".31")*M) < 1
    # Expand kh and the exponential through second order.
    assert hi*R*Q(17, 16)**2/8 < Q("1.2")
    D = 17*T/16-2+3*X/4
    assert D.between(6, "6.35")
    z = Q("3.18")
    assert hi+Q("3.175")*H+Q("1.2")*H**3 < z
    assert Q("1.034")*(z**3/6+Q("1.25")*z)+Q("1.2")*H+z*(z+hi)/2 < 20
    assert 21+hi*Q(17, 32)+Q("3.02")*Q(17, 16)*H < 24
    assert 24*Q("2.50014")**3 < 376
    for i in (-2, -1, 0, 1):
        C = i*i*PI*PI/8-17*T/32+Q("2.25")-11*X/16
        assert C.between("-3.02", "3.02") and (R*R*C).between(-19, 19)
        if abs(i) == 1:
            assert (-R*R*C).between("4.30", "4.31")
        if i == 0:
            assert (R*R*C).hi < -11*W
    assert Q("4.31")+Q(376, 256) < 6 and Q("4.30") > Q(376, 256)
    assert (19+Q(376, 256))/256 < lo*R/4


def inverse(n):
    return bound(1)/bound((n/R)**2-Q(17, 16)).sqrt()


def predict(key, x, a, b, err=0):
    a, b = Q(a)+err, Q(b)-err
    if not x.between(a, b):
        assert x.hi < a*W or x.lo > b*W
        MISSES.append(key)


def data(n):
    h = inverse(n)
    radius = h*h*h
    heights = {}
    for i in (-2, -1, 0, 1):
        time = (2*n+i)*PI*h-(2-3*X/4)*h*h
        w = exponential(T-time/2)*(1+B*h*h)
        assert w.between(".95", "1.05")
        heights[i] = w
    return heights, radius


def test(n):
    w, radius = data(n)
    left = n*(A-n*(w[-1]-1))
    right = n*(n*(1-w[1])-A)
    r = n*n*radius
    for tag, value in (("left", left), ("right", right)):
        predict((n, tag), value, "4.1", "4.5", Q(r.hi, W))

    def decide(c):
        v = 1+c/n
        assert (w[-2]-radius-v).lo > 0 and (w[0]+radius-v).hi < 0
        if (w[-1]-radius-v).lo > 0:
            return n
        if (w[-1]+radius-v).hi < 0:
            return n-1
        assert (w[-1]+radius-v).lo > 0 and (w[-1]-radius-v).hi < 0
        return -1

    edge, trial = decide(A), decide(A-Q("4.32")/n)
    wanted = n-1 if n <= 610 else -1 if n == 1000 else n
    if edge != n-1 or trial != wanted:
        MISSES.append((n, "call", edge, trial))
    return n, left.down(), right.down(), r.up(), edge, trial


def control(n, a):
    w, radius = data(a)
    i = 2*(n-a)
    c = -A/2 if n == a else A
    upper = a*(w[i]-1-radius)-c
    lower = c-a*(w[i+1]-1+radius)
    assert upper.lo*upper.hi > 0 and lower.lo*lower.hi > 0
    count = 2*n if min(upper.lo, lower.lo) > 0 else -1
    if n == a:
        predict((n, a, "above"), upper, "1.89", "2.04")
        predict((n, a, "below"), lower, "1.89", "2.04")
    else:
        predict((n, a, "above"), upper, "3.9", "4.03")
        predict((n, a, "below"), a*lower, "4.1", "4.5")
    tol = X*(A-Q(6, a))/a
    bits = 0
    while tol.lo*2**bits < W:
        bits += 1
    assert tol.hi*2**(bits-1) < W
    if count == -1 or (a == 256 and bits != 18) or (a == 10**12 and bits != 50):
        MISSES.append((n, a, "control", count, bits))
    return n, a, upper.down(), lower.down(), count, bits


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests = [test(n) for n in COUNTS]
    controls = [control(n, a) for n in COUNTS for a in [n, n+1]]
    assert len(tests) == 9 and len(controls) == 18
    save("tests.csv", "n left right radius edge trial", tests)
    save("controls.csv", "n a above below count bits", controls)
    print("491 produced nine tolerance and 18 ambiguity certificates")
    print("Forecast misses", len(MISSES), MISSES)
