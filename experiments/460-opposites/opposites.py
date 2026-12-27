"""Camera bounds for opposite ends of a diameter in a two-frequency ripple."""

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


def inequalities(pi, root, sine, cosine, A, B, c):
    # Spatial derivatives for either sine or cosine in the second term.
    phase = [(Q(2, 5)**r+Q(4, 5)**r)/8 for r in range(1, 5)]
    p = [1]
    for j in range(4):
        p.append(sum(comb(j, i)*phase[i]*p[j-i] for i in range(j+1)))
    assert max(p[1:]) <= Q(1, 4)
    assert sine.lo > Q(".9") and (2*sine*cosine).lo > Q(".66")
    assert 0 < cosine.lo <= cosine.hi < Q(".3626")
    assert 0 < c.lo <= c.hi < Q(".016")
    assert Q("1.242") < B.lo <= B.hi < Q("1.244")
    assert 0 < A.lo <= A.hi < Q(".224")
    k = 400000
    # Upper bound on the score apart from the completed square.
    assert (B.hi+c.hi**2+c.hi/4+Q(81000, k)) < Q("1.466")
    assert B.lo-Q(81000, k) > 1
    assert Q("1.466")-Q("2.184")**2 < Q("-2.8")
    assert 3 < pi.lo and 5*pi.hi/64 < Q(".25")
    assert Q(3*4, 25) < Q(".5")
    # Double sine and mixed sine family.
    assert Q("1.8")*pi.hi < Q(".66")*10
    assert Q(".33")-Q("1.5")/32 > Q(".28")
    assert 1-Q(1, 2)**2/6 > Q(".95")
    assert Q(2, 5)*Q(".95")*Q(".28")*32 > Q("2.2")
    # Guarantee at amplitude ratio 5/4.
    assert Q(4)/(root.hi+Q(1, 2000000)) > Q("1.788")
    x = Q("1.788")*pi.lo/10**6
    assert k*(x-x**3/6) > Q("2.24")
    assert Q("1.466")-(Q("2.24")/Q("1.813")-Q(".016"))**2 < Q("-.019")
    assert Q(1, 10)*Q(2, 5)**2 < Q(".019")


def lower(x, y):
    return Interval(min(x.lo, y.lo), min(x.hi, y.hi))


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
    inequalities(pi, root, sin, cos, A, B, c)
    sin2 = 2*sin*cos
    cos2 = 2*cos*cos-1
    delta = Q(1, 16)
    fib = [0, 1]
    residual = [2*pi]
    for _ in range(42):
        fib.append(fib[-1]+fib[-2])
        residual.append(-beta*residual[-1])

    def correction(k, z, S):
        s, w = trig(z, 1), trig(z, 0)
        drift = k*s-c*w
        return B*w*w - drift*drift + c*c*s*s - A*s*s*w*w/4 - c*S*s*w

    def pair(r, eta, h):
        k = 2*fib[r]/R
        assert k >= 400000
        x = h/(k*delta*sin)               # cos(xi)
        y = (1-x*x).square_root()         # positive sin(xi)
        U = delta*sin*x
        V = -eta*sin2*(2*x*y)
        odd = 2*delta*cos*x/R
        even = -4*eta*cos2*(2*x*y)/R
        return (correction(k, residual[r]+V+U, even+odd),
                correction(k, residual[r]+V-U, even-odd))

    tests, controls, misses = [], [], []
    d = 4*f-c
    factor = d*d/B
    bounds = [(factor-1).square_root()/(4*cos), factor.square_root()/(4*cos)]
    if not (Q("1.19") < bounds[0].lo <= bounds[0].hi < Q("1.21") and
            Q("1.38") < bounds[1].lo <= bounds[1].hi < Q("1.40")):
        misses.append("critical ratios")
    radius = 81000*R/(2*fib[40])
    largest = Q(0)
    for j in range(17):
        eta = Q(j, 128)
        lam = 4*eta*cos/delta
        norm = lam*lam
        if lam.hi < 1:
            cap = Interval(1)
            h_min = Interval(0)
        else:
            assert lam.lo > 1
            cap = norm
            h_min = d/lam
        h_mean = lam*d/(1+norm)
        limits = [B-d*d/(1+norm), B-d*d/cap]
        centers = [sum(pair(40, eta, h_mean))/2, lower(*pair(40, eta, h_min))]
        calls = [v.classify(radius) for v in centers]
        tests.append([j, lam.display(), *(v.display() for v in limits+centers), *calls])
        predicted = [1 if j >= 10 else -1, 1 if j >= 12 else -1]
        if calls != predicted or [v.classify(0) for v in limits] != predicted:
            misses.append(("signs", j))
        for target, actual in zip(limits, centers):
            gap = actual-target
            bound = max(abs(gap.lo), abs(gap.hi))+radius
            largest = max(largest, bound)
            if bound >= Q(".002"):
                misses.append(("distance", j))

    eta = Q(10, 128)
    lam = 4*eta*cos/delta
    for r in range(31, 43):
        n = 2*fib[r]
        radius = 81000*R/n
        h = lam*((-1)**r*4*f-c)/(1+lam*lam)
        first, second = pair(r, eta, h)
        average = (first+second)/2
        call = average.classify(radius)
        values = bounds+[first, second, average]
        controls.append([r, n, *(v.display() for v in values), call])
        if call != int(r > 31) or lower(first, second).classify(radius) != -1:
            misses.append(("diameter", r))
    assert len(tests) == 17 and len(controls) == 12
    print("460 largest absolute deviation bound in billionths", ceil(10**9*largest))
    print("460 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = camera()
    save("tests.csv", "j lambda mean minimum aim_mean aim_min call_mean call_min", tests)
    save("controls.csv", "r n threshold_mean threshold_min first second average call", controls)
