"""474. Certify finite aliases, pair-specific separation and adaptive stopping."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**240
R = Q(5, 2)
CARRIER = Q(17, 16)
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


def constants():
    assert PI.between("3.14", "3.142") and A.between(".222", ".224")
    assert C.between(0, Q(1, 64)) and B.between("1.242", "1.244")
    M = Q("1.001")
    base = 10**6
    lam2 = (base/R)**2-CARRIER
    assert lam2 > Q(base, 3)**2
    assert 1+Q(3, 2)/lam2 < M*M < 2
    assert 1+2*M**3 < Q("3.01") < base/3
    assert CARRIER*M < Q("1.064") and (M+1)*Q("1.064")*R < 6
    assert Q("3.142")*6 < 19
    assert 1+Q(1, 2)+Q(1, 8) > Q(12, 8)
    assert Q(1, 2)*R*R > 3
    assert Q("3.142")*R < 8
    assert Q(54*128, base)+Q("3.142") < 4
    assert 2*Q(".707")**2 < 1


def expect(key, ok):
    if not ok:
        MISSES.append(key)


def residue(x):
    j = (x.lo+W//2)//W
    v = x-j
    assert v.between("-0.5", "0.5")
    return v


@lru_cache(None)
def offsets(M, b):
    root = bound(b).sqrt()-1
    for q in range(1, M*M+1):
        d = 3*q
        pair = [abs(residue(d*x)) for x in (ALPHA, root)]
        if max(x.hi for x in pair)*M < W:
            return d, root
        assert max(x.lo for x in pair)*M > W
    raise AssertionError(("no simultaneous return", M, b))


def ideal(x):
    c, _ = trig(PI*residue(x))
    return c*c


def finite(j, n, next_term, M):
    first = 1 if n % 3 == 0 else Q(1, 4)
    b = 2 if first > Q(1, 2) else 3
    expect((j, "branch"), (b == 2) == (j % 4 == 0))
    d, x = offsets(M, b)
    m = n+d
    assert 0 < d <= 3*M*M and m < next_term and d % 3 == 0
    y, z = ideal(n*ALPHA), ideal(n*x)
    p, r = ideal(m*ALPHA), ideal(m*x)
    gap = abs(z-r)
    assert (gap+Q(54, m)).hi*M < 4*W
    assert (abs(y-p)+Q(54, m)).hi*M < 4*W
    assert Q(54, n) < Q(4, M)
    # The two pair-specific discriminating times also fall below 8.
    assert Q(1, 2*d)+Q(1, 4*n) < 1
    assert Q(".707")-Q("3.142")*d/(4*n)-Q(54, n)-Q(54, m) > Q(".67")
    return j, M, n, b, d, m, int(first*10**12), y.down(), z.down(), gap.down()


def limits(t):
    k = t/R
    q = PI*residue(t*ALPHA)
    w, s = trig(q)
    v = k*s-C*w
    val = B*w*w-v*v+C*C*s*s-A*s*s*w*w/4
    margin = abs(val)-81000/k
    assert margin.lo > 0
    steps = 1
    while margin.hi*2**steps <= 2*k*k*W:
        steps += 1
    assert margin.lo*2**steps > 2*k*k*W
    period = 2*PI/bound(k*k-CARRIER).sqrt()
    zero = 1
    while period.hi*2**(zero+1) <= W:
        zero += 1
    assert period.hi*2**zero <= W < period.lo*2**(zero+1)
    return (t-1).bit_length(), steps, zero, 1 if val.lo > 0 else -1


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    F = [0, 1]
    while len(F) <= 41:
        F.append(F[-1]+F[-2])
    assert F[31] > 10**6
    assert Q(".707")-Q("3.142")*3*128**2/(4*F[31])-Q(108, F[31]) > Q(".67")
    tests, controls = [], []
    for j in range(31, 41):
        n = F[j]
        for M in (32, 64, 128):
            tests.append(finite(j, n, F[j+1], M))
        for a in (1, 2):
            t = a*n
            bits, stop, zero, call = limits(t)
            expect((t, "stop", stop), 2*bits-5 <= stop <= 2*bits)
            expect((t, "zero", zero), zero in (bits-5, bits-4))
            expect((t, "call", call), call == (1 if a == 1 else -1))
            controls.append((j, a, t, bits, stop, zero, call))
    assert len(tests) == 30 and len(controls) == 20
    save("tests.csv", "j M n b d m first second third gap", tests)
    save("controls.csv", "j a t bits stop zero call", controls)
    print("474 certified 30 aliases and 20 precision limits")
    print("Forecast misses", len(MISSES), MISSES)
