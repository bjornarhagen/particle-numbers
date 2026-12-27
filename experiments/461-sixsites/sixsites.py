"""461. Bound opposite means and the minimum fitted from three deficits."""
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
W = 1 << 232
MISSES = []


class Box:
    """Intervals of whole 2^-232 ticks, rounded out at every operation."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        v = box(other)
        return Box(self.lo+v.lo, self.hi+v.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other

    def __mul__(self, other):
        v = box(other)
        corners = [a*b for a in (self.lo, self.hi) for b in (v.lo, v.hi)]
        return Box(min(corners)//W, -(-max(corners)//W))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = box(other)
        assert v.lo > 0
        return self*Box(W*W//v.hi, -(-W*W//v.lo))

    def square(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Box(lo//W, -(-max(self.lo**2, self.hi**2)//W))

    def root(self):
        return Box(isqrt(self.lo*W), isqrt(self.hi*W)+1)

    def inside(self, a, b):
        return F(a)*W < self.lo and self.hi < F(b)*W

    def show(self):
        cell = self.lo*10**6//W
        assert cell == self.hi*10**6//W
        return cell


def box(x):
    if isinstance(x, Box):
        return x
    x = F(x)*W
    return Box(x//1, -(-x//1))


def atan(d):
    assert d**161 > W
    return box(sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(80)))+Box(-1, 1)


def taylor(x, order):
    # cos, sin and the negative-argument exponential through degree 144.
    assert x.inside(-4, 4) and 4**145*W < factorial(145)
    if order == -1:
        assert x.hi < 0
        v = box(1)
        for j in range(144, 0, -1):
            v = 1+x*v/j
        return v+Box(-1, 1)
    u = y = (box(1), x)[order]
    dx = -x.square()
    for j in range(2+order, 145, 2):
        u = u*dx/(j*(j-1))
        y += u
    return y+Box(-1, 1)


PI = 16*atan(5)-4*atan(239)
ALPHA = (3-box(5).root())/2
GAMMA = PI*ALPHA
T = GAMMA*F(5, 2)
A = taylor(-T/2, -1)
B = 1+5*(1-A)/16
C = -1+17*T/32-3*(1-A)/4
SINE = taylor(GAMMA, 1)
ELL = 4*taylor(GAMMA, 0)/(5*SINE)


def constants():
    assert SINE.inside(".9", 1) and ELL.inside(0, ".4")
    assert A.inside(".222", ".224") and C.inside(0, F(1, 64))
    assert B.inside("1.242", "1.244")
    k = 400000
    b, a, c = F("1.244"), F(".224"), F(1, 64)
    q = F(".566")
    assert F("1.242")*(1-(q/k)**2)-(q+c)**2-a*(q/k)**2/4 > F(".90")
    assert b+c*c < F("1.245")
    assert b+c*c-(F("2.2")-c)**2 < F("-3.5")
    assert b+a/4+c*F(".4") < F("1.31")
    assert F("1.31")/16+F(81000, k) < F(".285")
    assert F(1, 16)+F("1.55")/k**2 < F(".063")
    assert (F(".93")**-2-1)/3 < F(".053")
    assert 1-F(".947")*F(".875") < F(".172")
    for error, yes, no in [(0, ".14", "1.99"), (F(".02"), ".07", "1.92")]:
        for gap, margin in [(F(".90"), yes), (F("3.5"), no)]:
            budget = F(".172")*gap+F("1.053")*(F(".285")+error)+error
            assert gap-F(5, 3)*budget > F(margin)
    assert F("1.245")+F(81000, k) < F("1.448") < F(37, 25)
    assert (4*q+c)**2+a/16+F(81000, k) < F("5.6") < F(37*4, 25)
    assert b+c*c+a/16+c/4+F(81000, k)+F(".02") < 2
    assert c+F(2, k) < 1


def coefficients(N):
    p = 1
    while F(".07")**(p+1)*8*N*N > F(".93"):
        p += 1
    terms = [F(1)]
    for j in range(1, p):
        terms.append(terms[-1]*F(2*j*j, (j+1)*(2*j+1)))
    return terms


def phase(n):
    turns = ALPHA*n
    nearest = (turns.lo+W//2)//W
    q = PI*(turns-nearest)
    s, w = taylor(q, 1), taylor(q, 0)
    k = F(2*n, 5)
    d0 = B*w.square()-(k*s-C*w).square()+C.square()*s.square()
    d0 -= A*s.square()*w.square()/4
    return d0, w.square()-s.square()


def deficits(j, m, b, l, n, terms):
    k = F(2*n, 5)
    d0, cos2q = phase(n)
    cos4q = 2*cos2q.square()-1
    height = F(1 if b else 0, 2**b)
    raw, curved = [], []
    err = F(81000, k)+F(".02")
    for i in range(3):
        r = height*SINE*taylor(PI*(4*i+l)/12, 0)
        s, w = taylor(r, 1), taylor(r, 0)
        cos2r = 1-2*s.square()
        cos4r = 2*cos2r.square()-1
        u = B*s.square()-A*(1-cos2r+cos4q*(cos2r-cos4r))/32
        u -= C*ELL*r*cos2q*s*w
        deficit = s.square()-(d0*cos2r+u)/(k*k)
        limit = F(".07")-err/(k*k)
        assert deficit.inside(-limit, limit), (j, m, b, l)
        raw.append(deficit*k*k)
        power, y = box(1), box(0)
        for term in terms:
            power *= deficit
            y += term*power
        curved.append(y*k*k)
    peak = Box(-min(x.hi for x in raw), -min(x.lo for x in raw))
    return minimum(curved), minimum(raw), peak


def minimum(values):
    a, b, c = values
    sq = (a-b).square()+(a-c).square()+(b-c).square()
    return (a+b+c-(2*sq).root())/3


def sign(value, radius):
    if value.lo > radius*W:
        return 1
    if value.hi < -radius*W:
        return -1
    assert value.inside(-radius, radius)
    return 0


def gatecase(j, n):
    _, q = phase(n)
    k = F(2*n, 5)
    a, b = (1+q)/2, (1+F(7, 8)*q)/2
    low = Box(min(a.lo, b.lo), min(a.hi, b.hi))-1/k
    high = Box(max(a.lo, b.lo), max(a.hi, b.hi))+1/k
    gate = -1 if high.hi < F(".93")*W or low.lo > F("1.07")*W else 1
    if gate == 1 and not Box(low.lo, high.hi).inside(".93", "1.07"):
        assert high.lo > F(".93")*W and low.hi < F("1.07")*W
        assert low.hi < F(".93")*W or high.lo > F("1.07")*W
        gate = 0
    if gate != -1:
        MISSES.append((j, "gate"))
    return j, n, low.show(), -(-high).show(), gate


def save(file, header, rows):
    with (ROOT/file).open("w", encoding="ascii", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    fib = [0, 1]
    while len(fib) <= 40:
        fib.append(fib[-1]+fib[-2])
    tests, controls = [], []
    for j in (31, 35, 36, 40):
        terms = coefficients(2*fib[j])
        controls.append(gatecase(j, fib[j]+2))
        for m in (1, 2):
            n = m*fib[j]
            assert n >= 10**6
            err = F(81000*5, 2*n)+F(".02")
            for b in (0, 2, 8, 10):
                for l in range(3):
                    key = (j, m, b, l)
                    score, raw, peak = deficits(*key, n, terms)
                    labels = (-sign(score, err*5*F("1.053")/3),
                              -sign(raw, err*5/3), sign(peak, err))
                    aligned = b == 0 or l == 2
                    predicted = (m == 1, m == 1 and (aligned or (b == 10 and j <= 35)),
                                 m == 1 and aligned)
                    for label, obs, pred in zip(("call", "linear", "bright"), labels, predicted):
                        if obs != (1 if pred else -1):
                            MISSES.append((*key, label, obs))
                    tests.append((*key, n, len(terms), score.show(), raw.show(), peak.show(), *labels))
    assert len(tests) == 96 and len(controls) == 4
    save("tests.csv", "j m b l n p score raw peak call linear bright", tests)
    save("controls.csv", "j n low high gate", controls)
    print("461 certified 96 triples and four gates")
    print("Forecast misses", len(MISSES), MISSES)
