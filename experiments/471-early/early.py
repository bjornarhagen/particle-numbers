"""Three-site early-time winding reconstruction and failure controls."""

import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 180
R = Q(5, 2)
INDEX = (31, 32, 38, 39, 40, 41)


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

    def down(self):
        ends = [x*10**9//GRID for x in (self.lo, self.hi)]
        assert ends[0] == ends[1]
        return ends[0]

    def nearest(self):
        ends = [(x+GRID//2)//GRID for x in (self.lo, self.hi)]
        assert ends[0] == ends[1]
        return ends[0]


def box(x, y=None):
    if isinstance(x, Box):
        return x
    if y is None:
        y = x
    assert isinstance(x, (int, Q)) and isinstance(y, (int, Q))
    return Box(floor(x*GRID), ceil(y*GRID))


def atan(q):
    series = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(69)]
    return box(sum(series[:-1]), sum(series))


def decay(t):
    assert t.inside(0, 3)
    total = term = box(1)
    for j in range(1, 16):
        term = term*(-t)/(2*j)
        old, total = total, total+term
    return Box(total.lo, old.hi)


def guards(pi):
    # At N >= 2e6 use s for the largest 1/N.
    s = Q(1, 2*10**6)
    assert (pi*R/4).inside("1.963", "1.964") and pi.inside("3.14", "3.15")
    assert Q("1.963")-5*s > Q("1.96") and Q("1.964")+5*s < Q("1.97")
    lo, hi = Q(".19999"), Q(".40001")
    assert lo < Q(1, 5)-s/4 and Q(2, 5)+s/4 < hi
    assert 1+Q(5, 16)+Q(1, 16)+Q(1, 4)+81001*5*s < 2
    assert 50+Q(4, 8)+Q(5, 4)/lo < 57
    assert Q("1.96")*lo-s/lo > Q(".39")
    assert Q("1.97")*hi+s/lo < Q(".79")
    assert Q(".78")-Q(".78")**3/6 > Q(".70") and Q("3.14")-Q("1.58") > Q(".78")
    assert Q("1.96")-s/lo**2 > Q("1.95") and Q("1.97")+s/lo**2 < 2
    assert Q(".70")*Q("1.95") > Q("1.35")
    assert R*(Q(".01")+57*s)/Q("1.35") < Q(".019")
    # Two Fourier bounds for the three-site mean.
    w, a = 3/R, Q(3, 32)
    W = w**3+a*w
    assert Q(3, 4)/w**3 < 1/W
    assert (1/W+(Q(1, 81)+Q(1, 162))/w**3)/Q("3.14") < Q(".177")
    tail = 2/(w*w+a)**2+2*(Q(1, 16)+Q(1, 24))/w**4
    assert tail < (128*Q(".008"))**2
    assert Q(".019")+R*Q(".185") < Q(".5")
    # Physical errors, first-site stress, and the two controls.
    assert 1/(1-s) < Q("1.001") and Q(".4")+s/4+Q(85, 32)*s*s < Q(".401")
    assert Q(".004004")+Q(".0025")+Q(".001604")+Q("100.01")*s < Q(".01")
    for ell, amp in [(2, Q(".26")), (3, Q(".1"))]:
        v = ell/R
        D = amp*v
        pairs = [(0, D), (D**2, v*D), (3*v*D**2, v*v*D+D**3),
                 (max(D**4+4*v*v*D**2, 3*v*v*D**2), v**3*D+6*v*D**3)]
        assert all(x*x+y*y < Q(1, 16) for x, y in pairs)
    assert Q("1.35")*Q(".016") > 114*s
    assert Q("3.15")/4+(10+114)*s < Q(".8")
    assert Q("3.15")/4-1+10*s+Q(425, 32)*s*s < Q("-.21")
    assert Q(".21")*Q(".70") > 114*s
    assert Q(".009")+57*s < Q(".01")
    assert Q(".52")-Q(".019") > Q(".5")


def rule(time):
    c = -1+17*time/32-3*(1-decay(time))/4

    def brightness(p):
        angle = time*p-c/p
        assert angle.inside(".39", ".79")
        z = -angle*angle
        total = term = box(1)
        for j in range(1, 19):
            term = term*z/(2*j*(2*j-1))
            last, total = total, total+term
        cos = Box(last.lo, total.hi)
        return cos*cos

    return brightness


def invert(F, p, sign, N):
    # The model decreases and the stress moves p by less than .01.
    assert Q(N, 5)-Q(1, 4)+Q(".042") <= p <= Q(2*N, 5)+Q(1, 4)-Q(".042")
    target = F(p)+Q(9*sign, 1000*N)
    lo, hi = p-Q(".01"), p+Q(".01")
    assert F(hi).hi < target.lo <= target.hi < F(lo).lo
    for _ in range(58):
        mid = (lo+hi)/2
        diff = F(mid)-target
        if diff.hi < 0:
            hi = mid
        else:
            assert diff.lo > 0
            lo = mid
    return box(lo, hi)


def cases(n):
    # First slope and common slope at the two other sites.
    for count, amp, ell in [(n, 0, 2), (n+1, Q(".26"), 2), (n+2, -Q(".26"), 2),
                            (2*n-1, Q(".1"), 3), (2*n, -Q(".1"), 3)]:
        x = ell*amp/R
        yield count, x, x if ell == 3 else -x/2


def trials():
    pi = 16*atan(5)-4*atan(239)
    guards(pi)
    fib = [0, 1]
    while len(fib) <= max(INDEX):
        fib.append(sum(fib[-2:]))
    tests, controls, misses = [], [], []
    for j in INDEX:
        small = fib[j]
        N = 2*small
        assert N >= 2000000
        time = pi*R/(4*N)
        F = rule(time)
        for a, (n, x, y) in enumerate(cases(small)):
            for b in (-1, 0, 1):
                if b:
                    first = invert(F, n/R+x, b, N)
                    other = first if x == y else invert(F, n/R+y, b, N)
                    average = R*(first+2*other)/3-n
                    one = R*first-n
                    shifts = average.down(), one.down()
                    call, alone = n+average.nearest(), n+one.nearest()
                    small_shift = average.inside("-.32", ".32")
                else:
                    mean, one = R*(x+2*y)/3, R*x
                    shifts = floor(mean*10**9), floor(one*10**9)
                    call, alone = n+round(mean), n+round(one)
                    small_shift = abs(mean) < Q(".32")
                tests.append([j, a, b, n, *shifts, call, alone])
                expected = n+(a == 1)-(a == 2)
                if call != n or alone != expected or not small_shift:
                    misses.append(("reader", j, a, b))

        k, K = small/R, (small+1)/R
        early = rule(time-Q(5, N**2))
        values = [N*(F(k+2*z/R)-F(K-2*z/R)) for z in (Q(".24"), Q(".26"))]
        values.extend([N*(F(k)-F(K)), N*(F(k)-early(K))])
        controls.append([j, N, *(v.down() for v in values)])
        for v, bounds in zip(values, [(".021", ".023"), ("-.023", "-.021"),
                                      (".55", ".56"), ("-.16", "-.15")]):
            if not (v+box(Q(-114, N), Q(114, N))).inside(*bounds):
                misses.append(("control", j, bounds))
    assert len(tests) == 90 and len(controls) == 6
    print("471 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = trials()
    save("tests.csv", "j a b n average first call alone", tests)
    save("controls.csv", "j N left right pure clock", controls)
