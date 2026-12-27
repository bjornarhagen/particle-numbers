"""468. Five brightness readings and exact collisions on smaller regular grids."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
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

    def down(self, scale=10**9):
        cell = self.lo*scale//W
        assert cell == self.hi*scale//W
        return cell

    def square(self):
        sq = self*self
        return Bound(0, sq.hi) if self.lo <= 0 <= self.hi else sq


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
ALPHA = (3-bound(5).sqrt())/2
GAMMA = PI*ALPHA
A = exponential(-R*GAMMA/2)
B = 1+5*(1-A)/16
C = -1+17*R*GAMMA/32-3*(1-A)/4
CG, SG = trig(GAMMA)


def constants():
    assert PI.between("3.14", "3.142") and A.between(".222", ".224")
    assert C.between(0, Q(1, 64)) and B.between("1.242", "1.244")
    assert SG.between(".9", 1) and CG.between(0, ".4")
    assert (2*CG/(R*SG)).between(0, ".4")
    c = Q(1, 64)
    k = 400000
    assert Q(".566")+c < Q(".582") and Q("2.2")-c > Q("2.18")
    assert Q("1.244")+Q(".224")/16+c/20 < Q("1.262")
    assert Q(81001, k) < Q(".20251")
    assert (Q(".25")+Q(".582")/k)**2+Q("1.5")/k**2 < Q(".063")
    assert Q(".07")+Q("1.5")/k**2 < Q(".071")
    assert Q("3.142")/2+Q(".25")+c/k < Q("1.83")
    assert Q("1.83")+Q(".27") < Q("3.14")
    t = Q(".27")
    assert (t-t**3/6)**2 > Q(".071")
    assert Q(".071")+c/k < Q(".072")
    assert Q("1.3")*Q(".072")+c/20 < Q(".095")
    assert (Q(".929")**-2-1)/3 < Q(".06")
    assert Q(".06")*Q("1.244")+Q("1.06")*Q(".31751")+Q(".02") < Q(".44")
    assert Q("1.733")**2 > 3 and Q(".44")*Q("1.733") < Q(".763")
    assert Q(".582")**2-Q("1.242")+Q(".763") < Q("-.14")
    assert Q("2.18")**2-Q("1.244")-Q(".763") > Q("2.74")
    assert Q("2.24")**2 > 5 > Q("2.236")**2
    assert Q("3.14")/(R*Q("2.245")) > Q(".55")
    assert Q("3.142")/(R*Q("2.231")) < Q(".566")
    al, ah, bl, bh = map(Q, [".534", ".582", "1.092", "1.14"])
    assert Q(".55")-c > al and Q(".566")+c < ah
    assert Q("1.1")-c/2 > bl and Q("1.132")+c/2 < bh
    assert 3*Q("1.242")/4+bl*bl-ah*ah > Q("1.78")
    assert 3*Q("1.244")/4+bh*bh-al*al < Q("1.95")
    assert (Q(".566")+Q("2.35")) < 5 and 4*Q(".566")+Q("2.4") < 5
    assert 2*Q("1.5")/(k*Q(".9")) < Q(".25")
    speed = 2*(5+c)*(Q(125, 6)+25*c/2)
    assert 25*(Q("1.244")+Q(".224")/4+c*c) < 33
    assert (speed+33)/k+Q(5, 128) < 1
    assert Q(9, 8)*81001/k < Q(".228")
    assert Q("1.78")-Q("1.2")**2+Q(".4")**2 >= Q(".50")
    assert 4-Q("1.2")**2-Q("1.95") >= Q(".61")
    assert Q("1.2")*al-Q(".4")*bh > Q(".18")
    assert Q("1.2")*bl-2*ah > Q(".14")
    assert Q("1.78")-Q("1.5")**2/2 > Q(".65")
    assert (Q("2.35")**2-Q(".8")**2)/2-Q("1.95") > Q(".49")
    assert Q("1.5")*al+bl/2-Q("1.95")/2 > Q(".37")
    assert Q(".8")*bl+Q("1.78")/2-Q("2.35")*ah > Q(".39")


@lru_cache(None)
def circle(a):
    x = PI*((a+10) % 20-10)/10
    return trig(x)


def coefficients(N):
    b = [Q(1)]
    while 8*N*N*Q(".07")**(len(b)+1) > Q(".93"):
        i = len(b)
        b.append(b[-1]*Q(2*i*i, (i+1)*(2*i+1)))
    return b


def fit(samples):
    cx, sy = bound(0), bound(0)
    for i, y in enumerate(samples):
        w, s = circle(8*i)
        cx += w*y
        sy += s*y
    return (sum(samples)-2*(cx.square()+sy.square()).sqrt())/5


def sign(v, err):
    if v.hi < -err*W:
        return 1
    if v.lo > err*W:
        return -1
    assert v.between(-err, err)
    return 0


def five(n, q, poly, h, l):
    k = n/R
    delta = Q(int(bool(h)), 2**h)
    error = 81000/k+Q(".02")
    raw, fixed = [], []
    for i in range(5):
        u, _ = circle(4*i+l)
        r = delta*SG*u
        slope = 2*delta*CG*u/R
        w, s = trig(q+r)
        speed = k*s-C*w
        gap = B*w*w-speed*speed+C*C*s*s-A*s*s*w*w/4-C*slope*s*w
        raw.append(-gap)
        loss = -gap/(k*k)
        gate = Q(".07")-error/(k*k)
        assert loss.between(-gate, gate)
        y, power = bound(0), bound(1)
        for coeff in poly:
            power *= loss
            y += coeff*power
        fixed.append(y*k*k)
    value, linear = fit(fixed), fit(raw)
    error *= Q("1.733")
    return (value.down(), linear.down(), sign(value, Q("1.06")*error), sign(linear, error))


def controls(p, k, L):
    a, b = abs(p-C), abs(2*p-C/2)
    H = 3*B/4+b*b-a*a
    assert H.between("1.78", "1.95")
    e = Q(9, 8)*81001/k
    det = b*b-a*a
    if L == 4:
        x = (H*b*b/det).sqrt()
        y = a*x/b
        assert x.between("1.2", 2) and y.between(".4", "1.2")
        margins = (H-Q("1.28")-e, Q("2.56")-H-e,
                   Q("1.2")*a-Q(".4")*b-e/2, Q("1.2")*b-2*a-e/2)
    else:
        c = H*H/4+2*b*b*H
        x = ((a*a*H*H+4*det*c).sqrt()-a*H)/(2*det)
        y = (a*x-H/2)/b
        assert x.between("1.5", "2.35") and y.between("-.5", ".8")
        margins = (H-Q("1.125")-e, Q("2.44125")-H-e,
                   Q("1.5")*a+b/2-H/2-5*e/6,
                   Q(".8")*b+H/2-Q("2.35")*a-5*e/6)
    slack = Bound(min(v.lo for v in margins), min(v.hi for v in margins))
    assert slack.lo > 0
    return x, y, slack


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    fib = [0, 1]
    while len(fib) <= 40:
        fib.append(fib[-1]+fib[-2])
    tests, checks = [], []
    for j in range(31, 41):
        n = fib[j]
        k = n/R
        q = PI*(n*ALPHA-fib[j-2])
        assert abs(k*q).between(".55", ".566")
        for L in (3, 4):
            row = controls(k*q, k, L)
            targets = (("1.9", 2), (".08", ".20"), (".2", 10)) if L == 3 else (
                ("1.5", "1.7"), (".7", ".9"), (".1", 10))
            for i, (v, (lo, hi)) in enumerate(zip(row, targets)):
                if not v.between(lo, hi):
                    assert v.hi < Q(lo)*W or v.lo > Q(hi)*W
                    MISSES.append((j, L, i))
            checks.append((j, L, *(v.down() for v in row)))
        if j in (31, 32, 39):
            poly = coefficients(2*n)
            for m in (1, 2):
                for h in (0, 2, 10):
                    for l in (0, 1, 2):
                        labels = five(m*n, m*q, poly, h, l)
                        correct = 1 if m == 1 else -1
                        expected = correct if h == 0 or (h == 10 and j <= 32) else -1
                        if labels[2:] != (correct, expected):
                            MISSES.append((j, m, h, l, labels[2:]))
                        tests.append((j, m, h, l, m*n, len(poly), *labels))
    assert len(tests) == 54 and len(checks) == 20
    save("tests.csv", "j m h l n degree score raw call linear", tests)
    save("controls.csv", "j L x y slack", checks)
    print("468 certified 54 scores and 20 edge checks")
    print("Forecast misses", len(MISSES), MISSES)
