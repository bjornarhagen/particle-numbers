"""478. Certify replay trials by interval evaluation of the squared speed."""
import csv
from fractions import Fraction as Q
from math import factorial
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

    def between(self, a, b):
        return Q(a)*W < self.lo and self.hi < Q(b)*W

    def down(self, scale=10**9):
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
    assert x.between(-1, 1) and 3*W < factorial(61)
    total = term = bound(1)
    for j in range(1, 61):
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
COUNTS = (1000001, 2000000, 14930352, 10**9, 10**12)
AMPLITUDES = tuple(map(Q, ("0", ".26", "-.26", "-.15", "-.171875")))


def constants():
    assert PI.between("3.14", "3.142")
    lo, hi = Q("3.14"), Q("3.142")
    k = 10**6/R
    t = Q(8, 10**6)
    assert hi/k < t and lo*k > 2 and Q(".01")/R**2 == Q(".0016")
    # The short-time integral bound and the brightness envelope.
    assert (13+64*t)/(1-3*t*t/2) < Q("13.01")
    assert Q("2.25")*Q("14.01")+4+4/k < 40
    B = Q("1.000002")
    assert 1+5*t/32 < B and 17*t/32 < Q(".00001")
    assert B-Q("1.6")**2+1+Q(".25")+40/k < 0
    assert B+9/k**2+Q("1.5")/k+40/k < Q("1.001")
    H = Q("1.001")
    assert 1+H/k**2 < H and 1/(1-t/2) < H
    assert H*Q(".01")+H**2*Q(".005") < Q(".02")
    # First bound the ratio. Then exclude n−b>=2.
    assert Q("1.98")*Q("1.9")**2/R**2 > H
    assert hi/4 < Q(".786")
    for a, y in ((2, Q("1.000002")), (3, Q("1.9"))):
        assert lo*a/R-Q("1.0016")*y-Q(".786") > Q(".7")
    assert t/4 < lo*Q(".001") and Q(".099")*lo > Q(".01")
    u = Q(".01")
    assert Q(".7")*(1-u**2/6) > Q(".69") and u-u**3/6 > Q(".009")
    assert Q(".99999")*(1-u*u/2) > Q(".99")
    assert Q(".009")*k-1 > Q("1.6")
    # The final two candidates, including simultaneous reading errors.
    y = Q("1.000001")
    delay = hi*(y-1)/R+(y*y-1)+Q(".0016")*y*y
    delay += (hi*(y-1)+y/k+Q(".01")*y/(R*10**6))/4+hi*y*t/8
    L = Q("3.1")
    assert delay < Q(".00162") and 1+hi*Q(".65")+delay < L
    v = Q(".0017")
    assert Q(".00163")+(L**3/6+L**2/2)/k**2 < v
    assert v*(2*hi*Q(".65")+v) < Q(".007")
    assert B-1+(B+1+Q(".25"))*(L/k)**2+L/(2*k)+40/k < Q(".0002")
    assert (hi*Q(".65"))**2-1 < 4 and 1-1/y**2 < Q(".000003")
    assert R**2*(Q(".0072")+4*Q(".000003"))+Q(".02") < Q(".08")
    assert R**2*(1-(hi/4)**2) > Q("2.08")
    assert R**2*(1-(lo*Q(".27"))**2) < Q("1.92")
    N = 2*10**6
    assert Q(".004004") + Q(".0025") + Q(".001604") + Q("100.01")/N < Q(".01")
    assert R*(Q(".01")+Q(57, N))/Q("1.35") < Q(".019")
    assert Q(".019")+R*Q(".185") < Q(".5")
    # Launch derivative bounds from 471.
    f = 2/R
    d = max(map(abs, AMPLITUDES))*f
    for re, im in ((0, d), (d*d, f*d), (3*f*d*d, f*f*d+d**3),
                   (d**4+4*f*f*d*d, f**3*d+6*f*d**3)):
        assert re**2+im**2 < Q(1, 16)


def trial(n, p, stress, b, correct=True):
    k, K, delta = n/R, b/R, AMPLITUDES[p]
    t = PI/K - int(correct)/K**2
    tau = t + Q(stress, 100*b*b)
    assert tau.between(0, Q(8, 10**6))
    A = exponential(-tau/2)
    B = 1+5*(1-A)/16
    c = -1+17*tau/32-3*(1-A)/4
    co, si = trig(2*tau/R)
    S = (4*delta/R)*co
    w, s = trig(k*tau+delta*si)
    V = k*s-c*w
    D2 = B*w*w-V*V+c*c*s*s-A*s*s*w*w/4-c*S*s*w
    timing = exponential((t-tau)/2)
    center = b*b*(timing*(1+D2/(k*k))-1) - Q(stress, 100)*exponential(t/2)
    radius = timing*(40*b*b/k**3)
    lower, upper = center-radius, center+radius
    if correct:
        slope = (n-b)/R+2*delta/R
        target = R*R*(1-PI*PI*slope**2)
        for end in (lower, upper):
            assert (end-target).between("-.08", ".08")
    if lower.lo > 2*W:
        result = 1
    elif upper.hi < 2*W:
        result = 0
    else:
        assert lower.hi < 2*W < upper.lo
        result = -1
    return lower.down(), upper.up(), result


def test(n, p, s):
    l1, h1, early = trial(n, p, s, n-1)
    l2, h2, own = trial(n, p, s, n)
    if own != 1:
        MISSES.append((n, p, s, "own", own))
    first = n-1 if early == 1 else n if early == 0 and own == 1 else -1
    expected = n
    if p == 2 or (p == 4 and s < 0):
        expected = n-1
    elif p == 4 and s == 0 and n == 1000001:
        expected = -1
    if first != expected:
        MISSES.append((n, p, s, "first", first))
    return n, p, s, l1, h1, l2, h2, first


def control(n, p):
    lo, hi, call = trial(n, p, 0, n, False)
    if call != int(p in (2, 3, 4)):
        MISSES.append((n, p, "control", call))
    bits = (1000*n*n-1).bit_length()
    assert Q(1, 2**bits) <= Q(".004")/(2*n)**2 < Q(2, 2**bits)
    if n == 10**12 and bits <= 88:
        MISSES.append((n, p, "bits", bits))
    return n, p, lo, hi, call, n-10**6+4, bits


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests = [test(n, p, s) for n in COUNTS for p in range(5) for s in (-1, 0, 1)]
    controls = [control(n, p) for n in COUNTS for p in range(5)]
    assert len(tests) == 75 and len(controls) == 25
    save("tests.csv", "n p s early_low early_high own_low own_high first", tests)
    save("controls.csv", "n p low high trigger shots bits", controls)
    print("478 certified 75 last-two-trial bounds and 25 uncorrected controls")
    print("Forecast misses", len(MISSES), MISSES)
