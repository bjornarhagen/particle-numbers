"""One camera on the damped ring. Enclose centers near the shared half lap."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 300
R = Q(5, 2)
COUNTS = (10**8, 102334155, 10**12, 10**14, 10**18)


class Box:
    """Interval on a dyadic grid. Constructor inputs are scaled integers."""

    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, x):
        y = box(x)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return x+(-self)

    def __mul__(self, x):
        y = box(x)
        z = [self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi]
        return Box(min(z)//GRID, -(-max(z)//GRID))

    __rmul__ = __mul__

    def __truediv__(self, x):
        y = box(x)
        assert y.lo > 0
        return self*Box(GRID**2//y.hi, -(-GRID**2//y.lo))

    def inside(self, a, b):
        return Q(a)*GRID < self.lo <= self.hi < Q(b)*GRID

    def integer(self):
        a, b = [(x+GRID//2)//GRID for x in (self.lo, self.hi)]
        assert a == b
        return a

    def display(self, places=9):
        lo, hi = [x*10**places//GRID for x in (self.lo, self.hi)]
        assert lo == hi
        return lo


def box(x, y=None):
    if isinstance(x, Box):
        return x
    if y is None:
        y = x
    assert isinstance(x, (int, Q)) and isinstance(y, (int, Q))
    return Box(floor(x*GRID), ceil(y*GRID))


def atan(q):
    series = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(77)]
    return box(sum(series[:-1]), sum(series))


def decay(t):
    x = box(t)
    assert 0 <= x.lo <= x.hi <= 14*GRID
    val = term = box(1)
    for j in range(1, 141 if x.hi > 5*GRID else 101):
        term = term*(-x)/j
        prev, val = val, val+term
    return Box(prev.lo, val.hi)


def sine(x):
    assert x.inside("-.00001", ".00001")
    val = term = box(1)
    z = -x*x
    for j in range(1, 9):
        term = term*z/(2*j*(2*j+1))
        prev, val = val, val+term
    return x*Box(prev.lo, val.hi)


def center(n, d, ell, T):
    if d*ell == 0:
        return ell*T/n, box(0)
    # The solution belongs to the starting bracket. Each image contains it.
    t = box(Q(-8, n), Q(8, n))
    for _ in range(10):
        shift = R*d*sine(3*t/R)
        t = (ell*T+shift)/n
    return t, n*shift


def product_bound(a, b, order):
    return sum(comb(order, i)*a[i]*b[order-i] for i in range(order+1))


def wave(k):
    p = [1]+[Q(1, 4)]*4
    A = [Q(1, 2**j) for j in range(5)]
    c = [3, Q(17, 32), Q(3, 16), Q(3, 32)]
    P = [4, 2, 1, 1]
    assert decay(4).inside(".018", ".02")
    assert -1+Q(17, 4)-Q(3, 4)*Q(".98") < Q("2.6")
    assert (Q("2.6")**2-1)/2+Q(5, 32) < 4
    for j in range(1, 4):
        assert product_bound(c, c, j)/2+6*A[j]/32 <= P[j]
    cubic = A
    for _ in range(3):
        cubic = [product_bound(cubic, p, j) for j in range(5)]
    H = [Q(x, 32) for x in (1, 2, 3, 5, 11)]
    assert all(x/32 <= y for x, y in zip(cubic, H))
    w1, w2, w3 = [3, 2, 2, 2], [5, 4, 5, 6], [1, 1, 2, 3]
    for j in range(4):
        assert product_bound(c, p, j) <= w1[j]
        assert (product_bound(P, p, j)+product_bound(c, p[1:], j)+H[j]) <= w2[j]
        assert 3*product_bound(c, H, j)+H[j+1] <= w3[j]
    assert sum(w2[:2])+2/k <= Q("9.1")
    assert sum(w1[:2])+Q("9.1")/k <= Q("5.1")
    force = ((Q(17, 16)+3*Q("1.25")**2)*Q("9.1")
             + 3*Q("1.25")*Q("5.1")**2+Q("5.1")**3/k)
    assert force+22+24+10/k < 200
    assert w2[1]+w2[2]+3*(w3[0]+w3[1])+(w3[1]+w3[2])/k < 16
    assert 1+3/k+5/k**2+1/k**3 < Q(17, 16)
    assert 1+8*16+Q(65, 2)*200 == 6629
    assert 3*Q(9, 8)**2-Q(17, 16) < 3
    e = decay(14)
    assert (e+box(1)/e).inside(0, 2*10**6)
    assert 6629*10**6 < 7*10**9 < k**3/16
    assert Q(9, 4)*(7*10**9+1)+30+25/k < 2*10**10


def guards(T, F, a, kap):
    n = 10**8
    k = n/R
    wave(k)
    assert T.inside("7.85", "7.86")
    assert F.inside(".01970", ".01971") and a.inside("1.963", "1.964")
    assert kap.inside(".149", ".152")
    assert (T+Q(3, 2)*T/(R*(k-Q(".25")))).inside(0, 8)
    assert 2*10**10/k == 500
    assert Q(21, 16)+9+Q(1, 16)+Q(3, 4)+500 < k
    assert 4/k+Q(".04")/n < Q(".000001")
    assert 1/(1-Q(".786")/(k-Q(".25"))) < Q("1.000001")
    assert (Q(".01")-Q(".000001"))/Q("1.000001")-Q(".000001") > Q(".004")
    assert Q(21, 16)+9+9+Q(3, 4)+500 < 530
    assert (2*R*R/(Q("7.86")**2)) > Q(".2")
    assert k < 2*(k-Q(".25"))-Q("1.572")
    assert 1+532/k**2 < Q("1.01")
    assert 530+Q("1.01")**2/Q(".8") < 532
    lower, upper = Q("1.963"), Q("1.964")
    assert Q(".01970")*(lower-(532*R**2+2*upper**2+upper*R/2)/n) > Q(".0386")
    assert Q(".01971")*upper < Q(".04")
    assert 530-2000+101 < -509
    assert 100*k/(k-Q(".25")) < 101 and Q(101, 4) < 26
    assert Q(100**3, 6)+15000+54 < 182000
    assert Q(17, 32)*101 < 54 and 206*182000 < k
    assert Q(21, 16)*100**2+Q(5, 32)*101 < 14000
    last = Q("9.25")*100**2/k**2+150/k
    assert Q(21, 16)+103**2+last+500 < 11500
    assert 101/(2-101/k**2) < 51 and 13+Q(101**2, 4)/k < 14
    assert 2*10**10+1+14000/k+last*k+14+51*11500/k < 201*10**8
    assert 201*10**8*R/10**12 == Q(".05025")
    assert Q(".149") > Q(".05025")
    assert R**2*Q(".20225")-lower**2/2+upper**3/(6*n) < 0
    assert 2*lower/(n+R/4) > 533/k**2
    assert 532*R**2/n < Q(".001")
    assert Q("7.86")/(1-Q(".3")/n) < 8


def stress(n, d10, ell, T, F, a):
    tau, offset = center(n, Q(d10, 10), ell, T)
    level = box(0) if not ell else n*(decay((T+tau)/2)-F)
    gap = level+n*F*(1-decay(a/(n+ell)))
    ranges = [(".115", ".117"), (".038", ".039"), ("-.039", "-.038")]
    ok = gap.inside(*ranges[ell+1])
    if d10*ell:
        ok &= (d10*ell*offset).inside("2.35", "2.36")
    else:
        ok &= offset.lo == offset.hi == 0
    if ell:
        ok &= (-ell*level).inside(".077", ".078")
    return offset.display(), level.display(), gap, ok


def classify(x, bound):
    if x.lo > bound.hi:
        return 1
    if x.hi < -bound.hi:
        return -1
    assert -bound.lo <= x.lo <= x.hi <= bound.lo
    return 0


def controls(n, T, F, a, kap):
    k = n/R
    low = n*F*(1-532/k**2-decay(a/n))
    high = n*F*(decay(a/(n+1))-(1+532/k**2)*decay(T/(2*R*(k+Q(".25")))))
    bare = F*kap*R**2
    edge = bare+n**2*F*(1-decay(a/n)-a/n)
    errors = F*R**2*201*10**8/k
    bits = 0
    while 3*2**bits < 100*n:
        bits += 1
    scalars = (low, high, bare, edge)
    good = low.inside(".0386", ".0388") and high.inside(".0386", ".0388")
    good &= bare.inside(".018", ".019") and edge.inside("-.020", "-.019")
    row = [n, bits, *(x.display() for x in scalars), classify(bare, errors), classify(edge, errors)]
    return row, good


def trials():
    T = R*(16*atan(5)-4*atan(239))
    F, a = decay(T/2), T/4
    c0 = -1+17*T/32-3*(1-F)/4
    kap = 1+5*(1-F)/16-c0/2+Q(1, 16)
    guards(T, F, a, kap)
    tests, checks, misses = [], [], []
    for n, bits in zip(COUNTS, [32, 32, 45, 52, 65]):
        for d in (-1, 0, 1):
            values = {ell: stress(n, d, ell, T, F, a) for ell in (-1, 0, 1)}
            for b in (-1, 0, 1):
                for ell in (-1, 0, 1):
                    offset, level, gap, ok = values[ell]
                    diff = gap+Q(29*b, 1000)
                    assert diff.lo*diff.hi > 0
                    stop = int(diff.hi < 0)
                    row = [n, d, b, ell, offset, level+29000000*b, diff.display(), stop]
                    tests.append(row)
                    if not ok or stop != int(ell == 1):
                        misses.append(("gate", row))
        row, ok = controls(n, T, F, a, kap)
        checks.append(row)
        if not ok or row[1] != bits or row[-2:] != ([0, 0] if n < 10**12 else [1, -1]):
            misses.append(("controls", row))
    assert len(tests) == 135 and len(checks) == 5
    print("485 aF and kappa in billionths", (a*F).display(), kap.display())
    print("485 forecast misses", misses)
    return tests, checks


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = trials()
    save("tests.csv", "n d10 b l offset level gap stop", tests)
    save("controls.csv", "n bits low high bare edge s0 s1", controls)
