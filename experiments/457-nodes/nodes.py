"""Second-order brightness bounds at phase matches and proposed bright offsets."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 185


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
    terms = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(49)]
    return Interval(sum(terms[:-1]), sum(terms))


def trig(x, odd):
    x = enclosure(x)
    assert -2 < x.lo <= x.hi < 2
    z = -x*x
    # cos or sinc with diminishing alternating terms after the first.
    term = total = Interval(1)
    for i in range(1, 31):
        j = 2*i+odd
        term = term*z/(j*(j-1))
        last, total = total, total+term
    series = Interval(last.lo, total.hi)
    return x*series if odd else series


def decay(t):
    assert 0 < t.lo < t.hi < 3
    term = total = Interval(1)
    for j in range(1, 66):
        term = term*(-t)/(2*j)
        last, total = total, total+term
    return Interval(total.lo, last.hi)


def product_bound(a, b, order):
    return sum(comb(order, i)*a[i]*b[order-i] for i in range(order+1))


def coefficient_bounds():
    R = Q(5, 2)
    ripple = [(1/R**j+2**j/(4*R**j))/4 for j in range(1, 5)]
    p = [1]
    for j in range(4):
        p.append(product_bound(ripple, p, j))
    assert max(p[1:]) <= Q(1, 4)
    p = [1]+[Q(1, 4)]*4
    A = [Q(1, 2**j) for j in range(5)]
    c = [1, Q(17, 32), Q(3, 16), Q(3, 32)]
    for j in range(1, 4):
        assert product_bound(c, c, j)/2 + 6*A[j]/32 <= 1
    assert Q(1, 2)+Q(5, 32) <= 1
    cubic = A
    for _ in range(3):
        cubic = [product_bound(cubic, p, j) for j in range(5)]
    H = [Q(x, 32) for x in (1, 2, 3, 5, 11)]
    assert all(x/32 <= y for x, y in zip(cubic, H))
    w1 = [1, Q(".8"), Q("1.75"), Q("2.75")]
    w2 = [Q("1.3"), Q("1.85"), 3, 5]
    w3 = [1, 1, 1, 3]
    for j in range(4):
        assert product_bound(c, p, j) <= w1[j]
        assert (product_bound([1]*4, p, j) + product_bound(c, p[1:], j)
                + H[j]) <= w2[j]
        assert 3*product_bound(c, H, j) + H[j+1] <= w3[j]
    k = 100
    assert sum(w2[:2])+Q(2, k) <= Q("3.2")
    assert sum(w1[:2])+Q("3.2")/k <= Q("1.84")
    force = ((Q(17, 16)+3*Q("1.25")**2)*Q("3.2")
             + 3*Q("1.25")*Q("1.84")**2 + Q("1.84")**3/k)
    assert force + 16+16+Q(8, k) < 64
    assert w2[1]+w2[2]+3*(w3[0]+w3[1])+Q(w3[1]+w3[2], k) < 12
    assert 1+Q(1, k)+Q(2, k**2)+Q(1, k**3) < Q(17, 16)
    assert 1+3*12+5*64 == 357
    assert Q(35700, k**3) < Q(1, 16)
    assert Q(9, 4)*35701+4+Q(4, k) < 81000
    assert Q(81000, 400000)+Q(1, 64**2)+Q(".224")/16+Q(1, 256) < Q(".222")
    assert Q("1.242")*(1-Q(".666")**2/400000**2) > Q("1.24")
    assert Q("1.24") - Q(".682")**2 - Q(".222") > Q(".5")
    assert Q("1.244") - Q("2.084")**2 + Q(".222") < Q("-2.8")


def camera():
    pi = 16*atan(5)-4*atan(239)
    root = Interval(5).square_root()
    R = Q(5, 2)
    beta = (root-1)/2
    angle = pi*(1-beta)
    time = R*angle
    A = decay(time)
    B = 1+5*(1-A)/16
    c = -1+17*time/32-3*(1-A)/4
    assert 0 < c.lo <= c.hi < Q(1, 64)
    assert Q(".222") < A.lo <= A.hi < Q(".224")
    assert Q("1.242") < B.lo <= B.hi < Q("1.244")
    sin, cos = trig(angle, 1), trig(angle, 0)
    f = pi/(R*root)
    r = cos/(1+(1+2*cos*cos).square_root())
    slope = (1-2*r*r)*sin*sin/(4*R)
    assert 0 < r.lo <= r.hi < Q(1, 2) and slope.lo > 0

    def correction(k, z, S):
        s, w = trig(z, 1), trig(z, 0)
        drift = k*s-c*w
        return B*w*w - drift*drift + c*c*s*s - A*s*s*w*w/4 - c*S*s*w

    fib = [0, 1]
    residual = [pi]
    for _ in range(50):
        fib.append(fib[-1]+fib[-2])
        residual.append(-beta*residual[-1])
    tests, controls, misses = [], [], []
    for b in (2, 6, 10):
        delta = Q(1, 2**b)
        g = delta*sin/R
        for j in range(31, 42):
            for m in (1, 2):
                n = m*fib[j]
                k = n/R
                assert n >= 10**6
                phase = m*residual[j]
                theta = ((-1)**j*m*m*f-c)/(n*g)
                shift = trig(theta, 1)
                node = correction(k, phase, 0)
                near = correction(k, phase-delta*shift*sin, -2*delta*shift*cos/R)
                far = correction(k, phase+delta*shift*sin, 2*delta*shift*cos/R)
                centers = [node, near, far, (near+far)/2]
                codes = [v.classify(81000/k) for v in centers]
                tests.append([b, j, m, n, *(v.display() for v in centers), *codes])
                wanted = 1 if m == 1 else -1
                other = -1 if m == 2 else (0 if j in (31, 32, 34) else (-1)**j)
                if codes != [wanted, 1, other, wanted]:
                    misses.append((b, j, m, codes))
    for j in range(42, 51):
        n = fib[j]
        k = n/R
        base = correction(k, residual[j], slope)
        twice = correction(2*k, 2*residual[j], slope)
        z = residual[j]+angle
        change = -c*slope*trig(z, 1)*trig(z, 0)
        codes = [base.classify(81000/k), twice.classify(81000/(2*k)),
                 change.classify(162000*R/(n+1))]
        centers = [slope, base, twice, change]
        controls.append([j, n, *(v.display() for v in centers), *codes])
        if codes != [1, -1, 0 if j <= 45 else -1]:
            misses.append(("skew", j, codes))
    assert len(tests) == 66 and len(controls) == 9
    print("457 sign forecast misses", misses)
    print("457 intervals straddling zero", sum(row[-2] == 0 for row in tests),
          sum(row[-1] == 0 for row in controls))
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    coefficient_bounds()
    tests, controls = camera()
    save("tests.csv", "b j m n node peak opposite mean s0 s1 s2 s3", tests)
    save("controls.csv", "j n slope node double change s0 s1 s2", controls)
