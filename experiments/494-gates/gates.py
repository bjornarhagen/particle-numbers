"""494. Enclose the inverse detector and margins at three gates."""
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
LARGE = (10**6, 1000003, 1346269, 10**12)
S = Q("1.00001")


def constants():
    assert PI.between("3.1415", "3.142")
    assert X.between(".000388", ".000389")
    assert Q(16, 47) < Q(".584")**2
    h = Q(".584")
    assert exponential(-T*17*h*h/32-PI*h/2).lo > Q(".09")*W
    assert Q(".09") > Q(1, 16)+Q(1, 64)
    assert max(Q(".05")/5, Q(A.hi, 256*W)) < Q(1, 64)
    # Signs near 2n from 491 (2) and its remainder 376/n³.
    for i in (-2, -1, 0, 1):
        c = R*R*(i*i*PI*PI/8-17*T/32+Q("2.25")-11*X/16)
        assert c.between(-19, 19)
        if abs(i) == 1:
            assert (-c).between("4.30", "4.31")
        if i == 0:
            assert c.hi < -11*W
    assert Q(376, 256) < Q("4.30") and Q("4.31")+Q(376, 256) < 6
    assert 19+Q(376, 256) < 128*Q(A.lo, W)
    # Detector shifts from 489. The right hand side decreases with n.
    N = LARGE[0]
    assert (T+Q("3.5")).hi < W*12 and exponential(bound(".7")).lo > 2*W
    assert (N*inverse(N)).hi < W*Q("2.50001")
    assert (1+Q(1, N))*(12*S+47*Q("2.50001")**2/N) < 16*(1-12*S/N)
    assert Q("2.01")/R < Q(".81") and Q("1.81")/4 < 1


def inverse(n):
    return bound(1)/bound((n/R)**2-Q(17, 16)).sqrt()


def predict(key, x, a, b, err=0):
    a, b = Q(a)+err, Q(b)-err
    if not x.between(a, b):
        assert x.hi < a*W or x.lo > b*W
        MISSES.append(key)


def test(n, H):
    m = n+1
    a, b = X/32, X
    eta = X/m
    d = w = eta/4
    assert (a-d).lo > 0 and (b-d-a).lo > 0 and (a-w).lo > 0
    # Linear interpolation from a to the upper clipping level.
    G = a+w*(X/2-a)/(b-d-a)
    bend = m*(G-a)/X
    predict((n, H, "bend"), bend, ".1209", ".1211")
    # Cancel X exactly in the first slope before taking its floor.
    ratio = (a-w)/(d/(1+H))
    slope = (Q(m, 8)-1)*(1+H)
    assert ratio.lo <= slope*W <= ratio.hi
    stretch = slope//1
    if stretch <= Q(".12")*m*(1+H):
        MISSES.append((n, H, "stretch"))
    rate = w/(m*H)
    bits = 0
    while rate.lo*2**bits < W:
        bits += 1
    assert bits > 0 and rate.hi*2**(bits-1) < W
    if (n, H) in ((10**6, 1), (10**12, 10**9)):
        if bits != (54 if H == 1 else 123):
            MISSES.append((n, H, "bits"))
    return n, H, 2*n-1, bend.down(), stretch, bits


def control(n):
    h = inverse(n)
    low = n < 256
    c = Q(".05") if low else A-Q(6, n)
    split = Q(1, 32)-2*c/n
    reach = exponential(T-(2*n+1)*PI*h/2)-Q(1, 16)-c/n
    margin = Q(".5")-c if low else (6-Q("4.31")-Q(376, n))/n
    for label, x in (("split", split), ("reach", reach), ("margin", margin)):
        hi = ".001" if label == "split" and n == 256 else 1
        lo = 0
        if label == "reach":
            if n == 5:
                lo, hi = ".03", ".05"
            elif n >= 256:
                lo = ".90"
        predict((n, label), bound(x), lo, hi)
    shifts = [-1, -1]
    if n >= 10**6:
        excess = (1+47*h*h)*exponential(bound(12*S/n))-1
        for i, scale in enumerate((32, 16)):
            s = (n+1)*(X/scale)*excess/X
            predict((n, scale), s, Q(".37")*(i+1), Q(".38")*(i+1))
            shifts[i] = s.up()
    down_split = split*10**12//1 if low else split.down()
    return n, down_split, reach.down(), margin*10**12//1, *shifts


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests = [test(n, H) for n in LARGE for H in (1, 10**3, 10**9)]
    controls = [control(n) for n in (5, 6, 7, 8, 34, 255, 256, 610, *LARGE)]
    assert len(tests) == len(controls) == 12
    save("tests.csv", "n H J bend stretch bits", tests)
    save("controls.csv", "n split reach margin a_shift g_shift", controls)
    print("494 produced 12 finite prefixes and 12 guard calculations")
    print("Forecast misses", len(MISSES), MISSES)
