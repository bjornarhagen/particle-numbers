"""495. Independent binary intervals, center bisection and scaled differences."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import factorial
from pathlib import Path


S = 1 << 220


class Bound:
    def __init__(self, low, high):
        assert isinstance(low, int) and isinstance(high, int) and low <= high
        self.lo, self.hi = low, high

    def __add__(self, x):
        return Bound(self.lo+x.lo, self.hi+x.hi)

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __mul__(self, x):
        products = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Bound(min(products)//S, -((-max(products))//S))

    def __truediv__(self, n):
        assert isinstance(n, int) and n > 0
        return Bound(self.lo//n, -((-self.hi)//n))

    def inv(self):
        assert self.lo > 0
        return Bound(S*S//self.hi, -((-S*S)//self.lo))

    def __abs__(self):
        if self.hi <= 0:
            return -self
        return Bound(max(0, self.lo), self.hi)

    def floor(self, scale=1):
        x = self.lo*scale//S
        assert x == self.hi*scale//S, "rounding not isolated"
        return x

    def nearest(self):
        return (self + (ONE/2)).floor()

    def positive(self):
        assert self.lo > 0 or self.hi < 0, "undecided interval"
        return self.lo > 0


def val(n):
    return Bound(n*S, n*S)


def arctan(d):
    a = sum(Fraction((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(120))
    b = a + Fraction(1, 241*d**241)
    return Bound((a*S)//1, -((-b*S)//1))


def beta():
    lo, hi = 0, S
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*(mid+S) < S*S:
            lo = mid
        else:
            hi = mid
    return Bound(lo, hi)


def sine(z):
    assert abs(z).hi < 4*S
    h = z/2
    q = h*h
    sn = cs = ONE
    for j in range(84, 0, -2):
        sn = ONE - q*sn/(j*(j+1))
        cs = ONE - q*cs/(j*(j-1))
    return val(2)*(h*sn+ROUND)*(cs+ROUND)


def attenuation(t):
    assert abs(t).hi < 4*S
    series = ONE
    for j in range(90, 0, -1):
        series = ONE + t*series/(2*j)
    return (series+ROUND).inv()


ROUND = Bound(-1, 1)
ONE = val(1)
assert (2**85)*S < factorial(85) and 8*2**91*S < factorial(91)
PI = val(4)*(arctan(2)+arctan(3))
BETA = beta()
T = PI*val(5)*(ONE-BETA)/2
MARK = attenuation(T)


def kappa(t, a):
    return val(25)/16+val(11)*(ONE-a)/16-val(17)*t/64


def scalar_checks():
    assert 31415*S < 10000*PI.lo <= 10000*PI.hi < 31416*S
    assert 29999*S < 10000*T.lo and 100000*T.hi < 299999*S
    assert 223*S < 1000*MARK.lo and 1000*MARK.hi < 224*S
    kap = kappa(T, MARK)
    assert 129*S < 100*kap.lo <= 100*kap.hi < 131*S
    assert 100*sine(val(4)*T/5).lo > 67*S
    assert 1000*attenuation(val(3)).lo > 222*S
    k = 4000000
    lo, hi = Fraction("3.1415"), Fraction("3.1416")
    assert 71*100000 < 10*k and (3*hi/2+Fraction(3, 4))/(1-Fraction(1, 4*k)) < Fraction("5.5")
    assert lo/2-Fraction(".75") > Fraction(".81")*(1+Fraction(1, 4*k))
    assert 259+52*6+3 < 7200/hi**2
    assert 58*14+48+1 < 870 and Fraction(601*17, 3200)+54 < 58
    assert 870+45+166 < k//10 and 76+300+10 < 500
    assert Fraction(81005, k) + Fraction(16, 222) < Fraction(93, 1000)
    assert 40*1000 < k and Fraction(121, 32)*(1+Fraction(4, k)) < Fraction(379, 100)
    assert lo/(2+Fraction(1, 2*k))-Fraction(188, 1000*k) > Fraction(157, 100)
    assert hi/(2-Fraction(1, 2*k))+Fraction(188, 1000*k) < Fraction(1571, 1000)
    assert 1310000-1570**2//2 + 94001 < 174000
    assert 174*hi/1570 + Fraction(379, 100*k) < Fraction(35, 100)
    assert 1500 < 478*lo and 478001 < 500000
    assert 1230 < 1570*lo/4 and 1571*hi/4 < 1240
    assert 566+350 < 1230 < 1240 < 2200-350
    assert 61*224*25 < 400000


def fib(i):
    if i == 0:
        return 0, 1
    a, b = fib(i//2)
    even, odd = a*(2*b-a), a*a+b*b
    return (odd, even+odd) if i % 2 else (even, odd)


@lru_cache(maxsize=None)
def data(i, r):
    n = r*fib(i)[0]
    assert 10**7 <= n < 2*10**8
    if r > 1:
        assert fib(i+r-1)[0] < n < fib(i+r)[0]
    drift = val(r)
    for _ in range(i):
        drift = -drift*BETA
    assert 2*abs(drift).hi < S
    return n, val(2*n)/5, PI*drift


def amplitude(menu, drift):
    if menu == 6:
        return -drift*sine(val(4)*T/5).inv()
    return val((0, 60, -60, 10, -10, 24)[menu])/100


@lru_cache(maxsize=None)
def peaks(i, r, menu):
    _, k, drift = data(i, r)
    ell = (0, 1, 1, 3, 3, 2, 2)[menu]
    amp = amplitude(menu, drift)
    assert abs(amp).hi*100 < (26 if menu > 4 else 61)*S
    invk = k.inv()
    centers = []
    for offset in (-1, 0, 1):
        # Solve z−(m+offset)π=0 in the variable k(t−T).
        constant = drift - val(offset)*PI
        low, high = -6*S, 6*S
        assert abs(constant).hi+abs(amp).hi < high
        for _ in range(156):
            mid = (low+high)//2
            x = Bound(mid, mid)
            residual = x + constant
            if ell:
                arg = (T+x*invk)*val(2*ell)/5
                residual = residual + amp*sine(arg)
            if residual.lo > 0:
                high = mid
            elif residual.hi < 0:
                low = mid
            else:
                # The slope in this coordinate exceeds 1/2.
                spread = 2*abs(residual).hi
                low, high = max(low, mid-spread), min(high, mid+spread)
                break
        dt = Bound(low, high)*invk
        ratio = attenuation(dt)
        a = MARK*ratio
        assert 222*S < 1000*a.lo and 1000*a.hi < 224*S
        centers.append((ratio, kappa(T+dt, a)))
    return centers


def local(i, r, menu, bias):
    _, k, _ = data(i, r)
    v = []
    for ratio, kap in peaks(i, r, menu):
        # Work in units k*v. Heights enter as ratios to the marker.
        scaled_w = k*(ratio-ONE) + ratio*(kap+val(bias)/25)*k.inv()
        v.append(scaled_w*(ONE-scaled_w*k.inv()/2))
    assert v[0].positive() and not v[-1].positive()
    use = 1 if v[1].positive() else 0
    spacing = v[use]-v[use+1]
    assert 1570*S < 1000*spacing.lo and 1000*spacing.hi < 1571*S
    return use-1, spacing, v[use]*spacing.inv()


def read(i, r, menu, bias):
    _, k, _ = data(i, r)
    x, a, h = local(i, r, menu, bias)
    y, b, j = local(i, r, (0, 2, 1, 4, 3, 5, 6)[menu], bias)
    size = a+b
    correction = k.inv()/2
    pair = h+j - size*correction
    p = (h-j-(a-b)*correction).nearest()

    def distance(total):
        offset = (total/2).nearest()
        return val(4)*k*abs(total-val(2*offset))*size.inv()

    q = distance(pair-val(p))
    plain = distance(h+j-val((h-j).nearest()))
    naive = distance(pair)
    calls = tuple(int((ONE-score).positive()) for score in (q, plain, naive))
    return x, y, p, q, calls


def verify(filename, columns, rows):
    with Path(__file__).resolve().with_name(filename).open(newline="") as file:
        records = csv.reader(file)
        assert next(records) == columns.split()
        for line, row in enumerate(rows, 2):
            got = next(records)
            assert got == [str(e) for e in row], (filename, line, row, got)
        assert next(records, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    opts = parser.parse_args()
    scalar_checks()
    tests, controls, misses = [], [], []
    for i in (36, 37, 38, 39):
        for r, (lower, upper) in enumerate(((25, 65), (160, 205), (385, 435)), 1):
            n, k, drift = data(i, r)
            for menu in range(5):
                for bias in (-1, 0, 1):
                    x, y, p, q, calls = read(i, r, menu, bias)
                    tests.append([i, r, menu, bias, n, x, y, p, q.floor(10**9), *calls])
                    if menu == 0:
                        want = (-int(i % 2 == 1 and r == 3),)*2
                    else:
                        want = (-1, 0) if menu in (2, 3) else (0, -1)
                    expected = (int(r == 1), int(r == 2 and i % 2 == 1),
                                int(menu == 0 and r == 1))
                    if not ((x, y) == want and p == y-x and calls == expected and
                            lower*S < 100*q.lo and 100*q.hi < upper*S):
                        misses.append((i, r, menu, bias))
            for c in (1, 2):
                menu = c+4
                _, _, p, q, calls = read(i, r, menu, 0)
                delta = 24*10**10 if c == 1 else amplitude(menu, drift).floor(10**12)
                controls.append([i, r, c, n, delta, p, q.floor(10**9), calls[0]])
                z = q*k.inv() if c == 1 else q
                left, right = (12, 14) if c == 1 else (9, 13)
                if not (p == 0 and calls[0] == c-1 and
                        left*S < 100*z.lo and 100*z.hi < right*S):
                    misses.append(("control", i, r, c))
    verify("tests.csv", "i r a b n j1 j2 p score call uncorrected unaligned", tests)
    verify("controls.csv", "i r c n delta p score call", controls)
    if opts.details:
        print("495 positive", sum(t[9] for t in tests),
              "different high indices", sum(t[5] != t[6] for t in tests))
        print("495 errors with complete rule, without correction, without alignment",
              [sum(t[j] != int(t[1] == 1) for t in tests) for j in (9, 10, 11)])
        print("495 even-harmonic errors", sum(t[7] != int(t[1] == 1) for t in controls))
    print("495 checked", len(tests), "cases and", len(controls), "even controls")
    print("495 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
