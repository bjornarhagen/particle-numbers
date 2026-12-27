"""470. Check two families at the golden clock and bound their image gaps."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**240
R = Q(5, 2)
OFFSET = 1346269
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

    def up(self, scale=10**12):
        return -(-self).down(scale)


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
def constants(fib):
    assert PI.between("3.14", "3.142")
    assert A.between(".222", ".224") and B.between("1.242", "1.244")
    assert C.between(0, Q(1, 64))
    assert fib[31] == OFFSET
    qd = -PI*(fib[31]*ALPHA-fib[29])
    assert qd.between(Q("1.04e-6"), Q("1.051e-6"))
    floor = 10**7
    c = R/(64*floor)
    assert Q("3.142")/floor < Q(".315e-6")
    assert Q(".315e-6")+c < Q(".319e-6")
    assert Q("1.04e-6")-Q(".315e-6") == Q(".725e-6")
    assert Q("1.051e-6")+Q(".315e-6")+c < Q("1.37e-6")
    assert Q(".319e-6")+Q("1.37e-6") < Q("1.7e-6") < Q(3, OFFSET)
    assert 1751*Q("1.7e-6") < Q(".003")
    assert Q("1.242")-Q("1.3")*Q("1.37e-6")**2 > 0
    # cos(2r) positive here, so B+(A/4)cos(2r) is positive.
    assert 1-2*Q("1.37e-6")**2 > 0
    t = Q(".725e-6")
    assert t-t**3/6 > Q(".724e-6")
    raw = Q(".724e-6")**2-Q(".319e-6")**2
    assert raw-162002*R**3/floor**3 > Q("4e-13")
    x = Q(".135")
    assert Q(OFFSET, floor) < x
    assert R**2*(2+x)/(1+x)**2 > 10
    assert 162004*R**3/OFFSET < Q("1.89")
    assert Q("1.24")*10-Q("1.89") > 10
    assert Q("1.244")*Q("12.5")+Q("1.89") < 18


def prime(n):
    assert 10**7 <= n < 10**10
    if not n % 2:
        return 0
    return int(all(n % candidate for candidate in range(3, isqrt(n)+1, 2)))


def brightness(r, n):
    w, s = trig(r)
    height = B*w*w-A*s*s*w*w/4
    return w*w+height*(R/n)**2


def case(j, l, fib):
    d = fib[31]
    assert d == OFFSET
    n = fib[j]+2*l*fib[j-1]
    m = n+d
    nearest = fib[j-2]+2*l*fib[j-3]
    residue = n*ALPHA-nearest
    distance = abs(residue)
    assert distance.between(0, Q("1e-7"))
    u = PI*residue-C*R/n
    v = PI*(m*ALPHA-nearest-fib[29])-C*R/m
    assert abs(u).between(0, Q(".319e-6"))
    assert (-v).between(Q(".725e-6"), Q("1.37e-6"))
    h = 1751*(abs(u)+abs(v))
    assert h.between(0, ".003")
    L = 1
    while L**11 < 2**14*n**3:
        L += 1
    gap = R**2*(Q(1, n**2)-Q(1, m**2))
    radius = R**3*(Q(1, n**3)+Q(1, m**3))
    low = Q("1.24")*gap-81002*radius
    high = Q("1.244")*gap+81002*radius
    mult = Q(n**3, d)
    assert 10 < low*mult < high*mult < 18
    budget = Q(1, 4*m*m)
    shared = 1 if high <= budget else -1 if low > budget else 0
    first, second = prime(n), prime(m)
    if first:
        assert not second and not m % 2
    expect = -1 if not l and j <= 39 else 0 if l and j == 38 else 1
    if shared != expect or (first and shared != 1):
        MISSES.append((j, l, "shared", shared))
    if not l and j in (43, 47) and not first:
        MISSES.append((j, l, "prime"))
    test = (j, l, n, m, first, second, distance.down(10**20), L, h.up(),
            mult*low*10**9//1, -(-mult*high*10**9//1), shared)
    diff = brightness(u, n)-brightness(v, m)
    lo, hi = diff-81001*radius, diff+81001*radius
    assert lo.lo > Q("4e-13")*W
    ratio = (lo/high).down(1)
    if ratio <= (10**6 if first else 1000):
        MISSES.append((j, l, "ratio", ratio))
    return test, (j, l, lo.down(10**24), hi.up(10**24), ratio)


def save(name, header, rows):
    with (HERE/name).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    fib = [0, 1]
    while len(fib) <= 47:
        fib.append(fib[-1]+fib[-2])
    constants(fib)
    tests, controls = [], []
    for j in range(38, 48):
        for l in (0, 1):
            row, control = case(j, l, fib)
            tests.append(row)
            controls.append(control)
    for l in (0, 1):
        if sum(t[4] for t in tests if t[1] == l) < 2-l:
            MISSES.append(("prime total", l))
    assert len(tests) == len(controls) == 20
    save("tests.csv", "j l n m first second distance L h low high shared", tests)
    save("controls.csv", "j l pure_low pure_high ratio", controls)
    print("470 verified 20 count pairs, with", sum(t[4] for t in tests), "prime starting counts")
    print("Forecast misses", len(MISSES), MISSES)
