"""477. Test a chronological count reader using outward dyadic bounds."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**240
R = Q(5, 2)
D = Q(425, 64)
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


def trig(x):
    # Real and imaginary parts of Taylor through degree 116.
    assert x.between(-4, 4) and 4**117*W < factorial(117)
    re, im = bound(1), bound(0)
    for j in range(116, 0, -1):
        re, im = 1-x*im/j, x*re/j
    return re+Bound(-1, 1), im+Bound(-1, 1)


PI = 16*atan(5)-4*atan(239)


def log_ratio(a, b):
    t = Q(a-b, a+b)
    assert 0 < t <= Q(1, 3) and 3*t**181*W < 1
    value = sum(2*t**j/j for j in range(1, 181, 2))
    return bound(value)+Bound(0, 1)


LOG2 = log_ratio(2, 1)
LOG1000 = 10*LOG2-log_ratio(128, 125)


def constants():
    assert PI.between("3.14", "3.142")
    assert LOG2.between(".69", ".70") and LOG1000.between("6.9", "7")
    n = 10**6
    assert D/2 > Q("3.3") and D/Q("1.99") < Q("3.4")
    assert 1-D/n**2 > Q(".99")**2
    assert Q(1, 9) < (1-D/n**2)/R**2
    assert Q("2.001")*Q("3.01")*3 < 19
    assert Q(19, n)+Q(".001") < Q(".0011") and Q(19, n)+Q(".0009") < Q(".001")
    assert Q("3.4")/n < Q(".09")
    assert 1-(Q(".09")*Q("3.142"))**2-Q(".0011") > Q(".9")
    z = Q(".11")*Q("3.14")
    assert 1-(z-z**3/6)**2+Q(".0011") < Q(".9")
    assert Q(".22")*Q("3.142") < Q("1.57")
    assert Q("3.3")/Q(".22") == 15 and Q("3.4")/Q(".09") < 38
    assert 38*2**14 < n and 2**6 > 38
    assert 2*Q("3.14")*Q(".09") > Q(".56")
    assert 2*Q("3.142")*Q(".22") < Q("1.39")
    x = Q(".56")
    assert 1-x*x/2+x**4/24+Q(".003") < Q(".86")
    assert 1-Q("1.39")**2/2 > Q(".003")
    assert Q(".86")**2 < 4*(1-Q(".86")**2)
    ratio = Q(22, 15*2**15)
    assert 2*Q("3.142")*Q("3.4")*ratio < Q(".0011")
    assert Q("3.14")*(15-Q("3.4")/n)/76 > Q(".61")
    assert Q(".61")-Q(".61")**3/6 > Q(".56")
    assert Q(".97")**2+Q(".2")**2 < 1
    assert Q(".97")*Q(".56")-Q(".2") > Q(".023")
    assert Q(".009")+Q(".0011")+Q(".003") < Q(".014") < Q(".2")
    assert 2*Q(".009")+Q(".0011")+Q(".003") < Q(".023")
    assert Q("3.14")*R/38 > Q(".20")
    assert Q("3.142")*R*(Q(1, 15)+ratio) < Q(".53")
    assert 1+Q(3, 2)/(Q(n*n, 9)) < Q("1.001")


def expect(key, value):
    if not value:
        MISSES.append(key)


def direction(turns):
    v = bound(turns)
    q = (v.lo+W//2)//W
    return trig(2*PI*(v-q))


def model(omega, time):
    # Twice brightness minus one for the late-time frequency.
    return direction(omega*time)[0]


def sign(v):
    assert v.lo > 0 or v.hi < 0
    return 1 if v.lo > 0 else -1


def timing(q, N, j, r, x, y):
    c, s = direction(Q(r, 2**j))
    u, v = x*c+y*s, x*s-y*c
    extra = u.between("-.2", ".2")
    if not extra:
        assert abs(u).lo > Q(".2")*W
    return q+j+Q(1, 2**j)+Q(int(extra), 4*N), extra, sign(-v if extra else u)


def omega(n):
    v = bound(n*n-D).sqrt()
    assert (n*(n-v)).between("3.3", "3.4")
    return v


def run(n, stress, forecast):
    freq = omega(n)
    err = Q(".0018")*stress
    q, p = 1, 0
    while True:
        x = model(freq, q)+(-1)**p*err
        if x.hi < Q(".8")*W:
            break
        assert x.lo > Q(".8")*W
        p += 1
        q *= 2
        assert 15*q < n
    expect((n, stress, "p", p), p == forecast)
    assert p >= 15 and 15*q < n < 38*q and x.between(0, ".86")
    assert (q*(n-freq)).between(".09", ".22")
    y = (1-x*x).sqrt()
    N, L = 38*q, p+6
    last, r, shifted = q, 0, 0
    for j in range(1, L+1):
        time, extra, ref = timing(q, N, j, r, x, y)
        assert time > last
        last = time
        shifted += extra
        report = model(freq, time)+(-1)**(p+j)*err
        if sign(report) != ref:
            r += 2**(j-1)
        assert r == n % (2**j)
    t = PI*R*last
    assert t.between(Q(".20")*n, Q(".53")*n)
    threshold = (LOG1000+t/2)/LOG2
    bits = -(-threshold).down(1)
    expect((n, stress, "bits", bits), Q(".14")*n < bits < Q(".39")*n)
    if n in (1740803, 1740807):
        expect((n, stress, "shift"), shifted > 0)
    reads = p+1+L
    assert reads <= 2*(n-1).bit_length() and reads == 2*p+7
    expect((n, stress, "call", r), r == n)
    return n, stress, p, reads, shifted, t.down(10**6), bits, r


def control(p):
    q = 2**p
    n = 425*(q//16)+3
    m = n+4
    for i in range(p+1):
        x = direction(Q(2**i, 8*q))[0]
        if i < p:
            assert x.lo > Q(".8")*W
        else:
            assert x.hi < Q(".8")*W
    y = (1-x*x).sqrt()
    shifted, costs = [], []
    for a in (n, m):
        freq = omega(a)
        z = a-freq
        costs.append(PI*(abs(q*z-Q(1, 8))+Q("3.125")*z)+Q(19, a))
        r = 0
        for j in (1, 2, 3):
            time, extra, ref = timing(q, 38*q, j, r, x, y)
            assert extra == (j == 3)
            if j <= 2:
                reply = direction(Q(a, 2**j)-Q(1, 8))[0]
                assert (a-n) % (2**j) == 0
                if sign(reply) != ref:
                    r += 2**(j-1)
                assert r == a % 2**j
            else:
                # At j=3 both unshifted common contrasts are zero.
                assert a % 8 in (3, 7) and r == 3
                shifted.append(model(freq, time))
    cost = Bound(max(v.lo for v in costs), max(v.hi for v in costs))
    gap = abs(shifted[0]-shifted[1])/2
    radius = Q(19, n)+Q(19, m)
    assert cost.hi < Q(".001")*W
    if cost.lo > Q(".00004")*W:
        MISSES.append((p, "cost"))
    else:
        assert cost.hi < Q(".00004")*W
    if not gap.between(Q(".88")+radius, Q(".90")-radius):
        assert gap.hi < (Q(".88")+radius)*W or gap.lo > (Q(".90")-radius)*W
        MISSES.append((p, "gap"))
    return p, n, m, cost.up(), gap.down()


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    tests = []
    for n, p in ((10**6, 15), (1346269, 16), (1740803, 16), (1740807, 16),
                 (2178309, 17), (63245986, 21), (10**9, 25), (10**12, 35), (2**40-1, 35)):
        for stress in (-1, 0, 1):
            tests.append(run(n, stress, p))
    controls = [control(p) for p in range(16, 25)]
    assert len(tests) == 27 and len(controls) == 9
    save("tests.csv", "n s p reads shifted time bits call", tests)
    save("controls.csv", "p n m cost gap", controls)
    print("477 certified 27 chronological paths and nine two-count controls")
    print("Forecast misses", len(MISSES), MISSES)
