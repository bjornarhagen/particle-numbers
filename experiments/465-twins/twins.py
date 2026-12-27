"""465. Construct finite smooth launches and bound the full image difference."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**240
R = Q(5, 2)
OFFSET = 832040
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
INV_MEAN = 693*PI/512


def verify_constants():
    assert PI.between("3.14", "3.142")
    assert A.between(".222", ".224") and B.between("1.242", "1.244")
    assert C.between(0, Q(1, 64)) and INV_MEAN.between(4, 5)
    k, c, h = 800000, Q(1, 64), Q(".02")
    assert c*(1+Q(1, 4*k)) < h
    assert c*(h+c)/4 < Q(".001")
    assert Q("1.244")+Q(".224")/8 < Q("1.3")
    assert Q(2, 3)*h**3+Q(".001")+Q("1.3")*h < 1
    assert Q("3.142")*Q(".45")+c*R < Q("1.5")
    limit = Q(3, OFFSET)
    assert 5*limit < Q(".00002")
    assert Q("1.242")-(Q("1.242")+Q(".224")/4)*(5*limit)**2 > Q("1.24")
    mean = Q(2)
    for l in range(3, 12, 2):
        mean *= Q(l-1, l)
    assert mean == Q(512, 693)
    assert 16**2 > 2*11**2 and 10395**2 * 2**6 < 2**33
    for s, cap in zip((1, 3, 5, 7), (32, 1024, 32768, 2**21)):
        f = Q(1)
        total = 0
        for l in range(0, 14, 2):
            f *= Q(l-11, l+13)
            total += 2*abs(f)*(l+2)**s
        assert total+Q(2**34, (11-s)*15**(11-s)) < cap
        total = sum(comb(11, a)*(11-2*a)**s for a in range(6))
        assert (2*INV_MEAN*total/2**11).hi < cap*W
    assert 2*(32+32768/R**4) < 1750
    assert 8*(1024+2**21/R**4)/R < 180000
    assert 180000*c/2 < 1500 < k*k
    z = Q(".007")
    assert 1751*limit < z and z+7*z*z+6*z**3+z**4 < Q(".25")
    assert limit*(Q(2**20, 11)*Q(".6")**3+1500*c/k) < Q(".08")
    assert Q(".08")*(1+Q("1.3")/k**2) < 1
    budget = 162004*R**3/OFFSET
    assert Q("1.24")*Q(125, 18)-budget > 5
    assert Q("1.244")*Q("12.5")+budget < 19


@lru_cache(None)
def transfer(l):
    turns = l*ALPHA
    rotations = (turns.lo+W)//(2*W)
    w, s = trig(PI*(turns-2*rotations))
    assert abs(s).lo*2*l > W
    return s, 2*l*w/R


def mode_table(limit):
    f = Q(1)
    for l in range(1, limit+1):
        if l % 2 == 0:
            f *= Q(l-13, l+11)
            # Coefficient of cos(lθ) in f.
            amp = bound(2*f)
        elif l <= 11:
            # Coefficient of sin(lθ) in g.
            amp = INV_MEAN*comb(11, (11-l)//2)*(-1)**((l-1)//2)/1024
        else:
            continue
        s, slope = transfer(l)
        yield l, amp, s, slope


def launch(table, first, second, k):
    shifts = [bound(0)]*4
    slopes = [bound(0)]*4
    factor = C/(2*k*k)
    for l, coeff, s, slope in table:
        # Cosine targets use a sine launch, sine targets a negative
        # cosine launch. In each convention D multiplies by s.
        psi0 = coeff*(second if l % 2 else first)/s
        psi = psi0-factor*slope*psi0/s
        delta, total = s*psi, slope*psi
        quadrant = (0, 1, 0, -1) if l % 2 else (1, 0, -1, 0)
        for a in range(4):
            value = quadrant[a*l % 4]
            if value:
                shifts[a] += value*delta
                slopes[a] += value*total
    return shifts, slopes


def center(k, z, slope):
    w, s = trig(z)
    speed = k*s-C*w
    scaled = B*w*w-speed*speed+C*C*s*s-A*s*s*w*w/4-C*slope*s*w
    return scaled/(k*k)


def picture(count, q, first, second, table):
    k = count/R
    assert k > 800000
    shifts, slopes = launch(table, first, second, k)
    results = []
    for a, (delta, total) in enumerate(zip(shifts, slopes)):
        z = q+delta
        r = z-C/k+C*total/(2*k*k)
        target = INV_MEAN*((a % 2)*first+(0, 1, 0, -1)[a]*second)
        results.append(((r-target)*k**3, center(k, z, total)))
    return center(k, q, bound(0)), results


def expect(key, ok):
    if not ok:
        MISSES.append(key)


def case(j, fib):
    n, d = fib[j], fib[30]
    assert d == OFFSET and n > 2*d
    m = n+d
    assert m < fib[j+1]
    limit = 1
    while limit**11 < 2**14*n**3:
        limit += 1
    assert limit >= 16
    expect((j, "limit"), limit*1000 < n)
    q = PI*(n*ALPHA-fib[j-2])
    t = q+PI*(d*ALPHA-fib[28])
    u, v = q-C*R/n, t-C*R/m
    h = 1751*(abs(u)+abs(v))
    assert h.between(0, ".007")
    scale = Q(n**3, d)
    diff = R**2*(Q(1, n**2)-Q(1, m**2))
    err = 81002*R**3*(Q(1, n**3)+Q(1, m**3))
    low = (Q("1.24")*diff-err)*scale
    high = (Q("1.244")*diff+err)*scale
    assert 5 < low < high < 19
    tol = scale/(4*m*m)
    call = 1 if high <= tol else -1 if low > tol else 0
    expect((j, "shared", call), call == (-1 if j <= 38 else 1))
    summary = (j, n, m, limit, u.down(10**18), v.down(10**18), h.up(),
               low*10**9//1, -(-high*10**9//1), call)
    table = list(mode_table(limit))
    p, small = picture(n, q, u, v, table)
    r, large = picture(m, t, v, u, table)
    pure = scale*(p-r)
    assert pure.lo > 25*W or pure.hi < 25*W
    expect((j, "pure"), pure.lo > 25*W)
    rows = []
    for a, ((x, first), (y, second)) in enumerate(zip(small, large)):
        assert x.between("-.08", ".08") and y.between("-.08", ".08")
        if not a % 2:
            assert x.lo > 0 or x.hi < 0
            assert y.lo > 0 or y.hi < 0
            expect((j, a, "small sign"), (x.lo > 0) == bool(j % 2))
            expect((j, a, "large sign"), y.hi < 0)
        change = scale*(first-second)
        assert change.between(5, 19) or change.hi < 5*W or change.lo > 19*W
        expect((j, a, "change"), change.between(5, 19))
        rows.append((j, a, x.down(), y.down(), change.down(10**9), pure.down(10**9)))
    return summary, rows


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify_constants()
    fib = [0, 1]
    while len(fib) <= 49:
        fib.append(fib[-1]+fib[-2])
    tests, controls = [], []
    for j in [*range(32, 41), 48]:
        result, rows = case(j, fib)
        tests.append(result)
        controls.extend(rows)
    assert len(tests) == 10 and len(controls) == 40
    save("tests.csv", "j n m L u v h low high shared", tests)
    save("controls.csv", "j a small large change pure", controls)
    print("465 certified ten count pairs and 40 angle checks")
    print("Forecast misses", len(MISSES), MISSES)
