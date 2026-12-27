"""One camera on the damped ring. One marker with a smooth starting ripple."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 300
R = Q(5, 2)
COUNTS = (10**6, 1346269, 102334155, 10**12, 10**16, 10**18)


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
    assert 0 <= x.lo <= x.hi <= 20*GRID
    val = term = box(1)
    for j in range(1, 181 if x.hi > 5*GRID else 101):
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
        shift = -R*d*sine(3*t/R)
        t = (ell*T+shift)/n
    return t, n*shift


def product_bound(a, b, order):
    return sum(comb(order, i)*a[i]*b[order-i] for i in range(order+1))


def wave(k):
    p = [1]+[Q(1, 4)]*4
    A = [Q(1, 2**j) for j in range(5)]
    c = [7, Q(17, 32), Q(3, 16), Q(3, 32)]
    P = [25, 4, 2, 1]
    assert decay(8).inside(0, ".001")
    assert -1+Q(17, 2)-Q(3, 4)*Q(".999") < 7
    assert 24+Q(5, 32) < 25
    for j in range(1, 4):
        assert product_bound(c, c, j)/2+6*A[j]/32 <= P[j]
    cubic = A
    for _ in range(3):
        cubic = [product_bound(cubic, p, j) for j in range(5)]
    H = [Q(x, 32) for x in (1, 2, 3, 5, 11)]
    assert all(x/32 <= y for x, y in zip(cubic, H))
    w1, w2, w3 = [7, 3, 3, 3], [27, 13, 13, 15], [1, 2, 3, 5]
    for j in range(4):
        assert product_bound(c, p, j) <= w1[j]
        assert (product_bound(P, p, j)+product_bound(c, p[1:], j)+H[j]) <= w2[j]
        assert 3*product_bound(c, H, j)+H[j+1] <= w3[j]
    assert sum(w2[:2])+3/k <= Q("40.1")
    assert sum(w1[:2])+Q("40.1")/k <= Q("10.1")
    force = ((Q(17, 16)+3*Q("1.25")**2)*Q("40.1")
             + 3*Q("1.25")*Q("10.1")**2+Q("10.1")**3/k)
    assert force+56+40+16/k < 720
    assert w2[1]+w2[2]+3*(w3[0]+w3[1])+(w3[1]+w3[2])/k < 36
    assert 1+Q("10.1")/k < Q("1.01")
    assert 1+16*36+Q(257, 2)*720 == 93097
    assert 93097*486*10**6/(1-Q(".786")) < 22*10**13
    assert Q("2.02")*(22*10**13+1)+378+729/k < 5*10**14
    e = 5*10**14/k
    assert 49+e < 50
    assert 99+Q(21, 16)+2+e < 150 and 2/Q(22, 7)**2 > Q(".2")
    assert 1+150/k**2 < Q("1.01") and 150-2000+101 < -50
    assert 100*k/(k-Q(".25")) < 101 < 26*4
    assert Q(100**3, 6)+35000+54 < 202000 and 214*202000 < k
    assert 13200+101 < 14000 and 107**2+3+351/k < 12000
    assert 101/(2-101/k**2) < 51 and 13+Q(101**2, 4)/k < 14
    assert 5*10**14+1+14000/k+492500/k+350+14+51*12000/k < 51*10**13


def guards(T):
    assert T.inside("7.853", "7.855")
    k = Q(400000)
    C = Q(17, 16)
    m, r = Q("1.01"), Q(".27")
    assert C*m < Q("1.08") and m*m < C
    assert 3*m*m-C < 2 < C+Q(".94")
    assert decay(Q(".375")).inside(0, ".688") and 3*m*m*Q(".688") < 2*C
    assert 2+6*m*r*r < Q("2.5") and 18*m*r+6*r**3 < 6
    assert 24*m*r < 7 and 18*m+36*r*r < 21
    u = Q("1.25")
    assert decay(1).hi < Q(".30")*u*GRID
    assert C/u**2+Q(".30")*Q(".94")*Q(".75")/2 < Q(".786")
    assert decay(20).lo*(486*10**6) > GRID
    D, E = Q("22.82"), Q("6.52")
    assert Q(".25")+Q("78.6")+(D+700/k)/u**2 < 100
    assert Q(".25")+(Q("4.25")+16*E+128*D)/k < Q(".26")
    assert 200/(u*k)+Q("78.6")+700/(u**2*k) < 100
    assert Q(".25")+(Q("4.25")+40+128*E)/k+200*486*10**6/(u*k)**2 < 1
    assert 5+16*Q("1.08")+128*Q(".54") < 92 < (m-1)*k
    assert Q("4.25")+16*Q(".54")+320 < 333 < (r-Q(".25"))*k
    assert Q(".25")+1+16*Q("1.08") < 19
    assert Q("1.5")*k+Q("1.58")+16*(Q("1.08")*k+Q(".54")) < 19*k
    assert 2*(19*m+92)+m*m/2 < 224
    assert 2*(19*m+92)*k+38*(2*k+19)+2*(k+19)*m+m*m/4 < 302*k
    assert 302 < Q(".7")*k and Q(".7")**2 < Q(".5")
    assert Q("15.71")+10/(k-Q(".25")) < 16
    assert 666+6*m*Q(".25")*92 < 810
    assert C/2 < Q(".54") and Q(3, 16)+C/4 < Q(".5")
    assert 6*(2*Q(".54")+8)/4 < 14
    assert 16*184+128*810+Q("4.25")+120+14 < 107000
    assert 107000*(m+1+7/k) < 216000
    assert 1/(k-Q(".25")-1) < 2/k and 14+2*m*m < 17
    assert 49+216000+Q(17**2, 4) < 220000
    assert Q("7.853")*k/(5*(k+Q(".25"))) > Q("1.57")
    assert Q("1.57")-Q(".55")*(1+Q("1.571")/k) > 2/R
    assert Q("1.57")-Q(".55")-Q("1.571")**2/(2*k) > 2/R
    assert Q("7.855")/(1-Q(".3")/10**6) < 8
    wave(Q(4*10**15))


def sign(lo, hi, mark):
    if lo.lo > mark*GRID:
        return 1
    if hi.hi < mark*GRID:
        return -1
    assert lo.hi < mark*GRID < hi.lo
    return 0


def certificate(n, d, ell, T):
    tau, offset = center(n, Q(d, 10), ell, T)
    scale = 220000*R**2/n
    if ell:
        ratio = decay(tau/2) if ell > 0 else box(1)/decay(-tau/2)
        mid = n*(ratio-1)
        low, high = mid-scale*ratio, mid+scale*ratio
        floors = [mid.display(), low.display(), -(-high).display()]
    else:
        mid = box(0)
        low, high = box(-scale), box(scale)
        floors = [0, floor(-scale*10**9), ceil(scale*10**9)]
    signs = [sign(low, high, mark) for mark in (-2, 0, 2)]
    row = [n, d, ell, offset.display(), *floors, *signs]
    ok = (-d*ell*offset).inside("2.35", "2.36") if d*ell else offset.lo == offset.hi == 0
    ok &= (-ell*mid).inside("3.926", "3.928") if ell else mid.lo == mid.hi == 0
    ok &= signs == ([-ell]*3 if ell else [1, 0, -1])
    return row, ok


def trials():
    T = R*(16*atan(5)-4*atan(239))
    guards(T)
    A = decay(T)
    B = 1+5*(1-A)/16
    c = -1+17*T/16-3*(1-A)/4
    kap = B-c/2+Q(1, 16)
    fixed = B-c*c
    assert kap.inside("-1.93", "-1.92")
    tests, checks, misses = [], [], []
    for n in COUNTS:
        for d in (-1, 0, 1):
            for ell in (-1, 0, 1):
                row, ok = certificate(n, d, ell, T)
                tests.append(row)
                if not ok:
                    misses.append(("gate", row))
    for n in (10**16, 10**17, 10**18):
        entries = [n]
        for v, a, lo, hi in [(kap, 51, "-2.1", "-1.7"), (fixed, 50, -43, -41)]:
            radius = a*10**13*R/n
            entries += [v.display(), (v-radius).display(), -(-v-radius).display()]
            if not (v+box(-radius, radius)).inside(lo, hi):
                misses.append(("center", n, a))
        checks.append(entries)
    assert len(tests) == 54 and len(checks) == 3
    print("490 forecast misses", misses)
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
    save("tests.csv", "n d10 l offset center low high minus exact plus", tests)
    save("controls.csv", "n peak low high fixed lower upper", controls)
