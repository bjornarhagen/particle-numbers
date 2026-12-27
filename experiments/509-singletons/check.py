"""509. Independent replay by binary intervals and equally spaced sine roots."""
import argparse
import csv
from fractions import Fraction
from math import factorial
from pathlib import Path


U = 1 << 416


class I:
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        return I(self.lo+y.lo, self.hi+y.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self+(-y)

    def __mul__(self, y):
        if isinstance(y, int):
            assert y >= 0
            return I(self.lo*y, self.hi*y)
        v = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(v)//U, -((-max(v))//U))

    def __truediv__(self, y):
        if isinstance(y, int):
            assert y > 0
            return I(self.lo//y, -((-self.hi)//y))
        assert y.lo > 0
        return self*I(U*U//y.hi, -((-U*U)//y.lo))

    def show(self, digits=9, nearest=True):
        offset = U//2 if nearest else 0
        n = (10**digits*self.lo+offset)//U
        assert n == (10**digits*self.hi+offset)//U, "open rounding"
        return n

    def smaller(self, y):
        assert self.hi < y.lo or y.hi < self.lo, "open comparison"
        return self.hi < y.lo


def exact(x):
    return I(x*U, x*U)


def angle(q):
    a = sum(Fraction((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(220))
    b = a+Fraction(1, 441*q**441)
    return I((a*U)//1, -((-b*U)//1))


def reciprocal_golden():
    a, b = 0, U
    while b-a > 1:
        c = (a+b)//2
        if c*(c+U) < U*U:
            a = c
        else:
            b = c
    return I(a, b)


ONE = exact(1)
PI = (angle(2)+angle(3))*4
G = reciprocal_golden()
TAIL = I(-1, 1)


def trig(x):
    assert 0 < x.lo <= x.hi < 2*U
    assert 2**161*U < factorial(161)
    t, a, b = ONE, x, ONE
    for j in range(2, 161, 2):
        t = -(t*x*x)/(j*(j-1))
        a, b = a+t*x/(j+1), b+t
    return a+TAIL, b+TAIL


def exp(x):
    assert -4*U < x.lo <= x.hi < 4*U
    assert 8*2**161*U < factorial(161)
    t = b = ONE
    for j in range(1, 161):
        t = t*x/(2*j)
        b = b+t
    return (b+TAIL)*(b+TAIL)


def fib(i):
    if i == 0:
        return 0, 1
    a, b = fib(i//2)
    c, d = a*(2*b-a), a*a+b*b
    return (d, c+d) if i % 2 else (c, d)


def residual(index):
    drift = PI
    for _ in range(index):
        drift = drift*G
    return drift


def conditions(menu, index):
    n, next_n = fib(index)
    if menu:
        r, q = menu, menu+1
        sine, cosine = trig(PI/(2*q))
        # sin(qv)/sin(v) has leading coefficient 2^r in cos(v).
        # Its root derivative has magnitude q/sin(v)^2. Hence
        # A=2^(2r-1)/q times sum sin(j pi/q), a cotangent.
        norm = cosine*(1 << (2*r-1))/(sine*q)
        excess = exact(0)
        least = ONE/q
    else:
        r, q = 2, fib(22)[0]
        assert q == 17711 and fib(20)[0] == 6765
        least = ONE-G
        sine, cosine = trig(PI*least)
        norm = exact(2)/(sine*cosine)
        excess = residual(22)
    denom = 10**(r+2)
    slope = norm*6/denom
    if 2*r > 5:
        slope = slope*(2*r)**4/(5**4)
    mismatch = excess*denom
    cost = exact((440100+2*q)*5*denom)/(2*n)
    basic = (n >= 10**7 and n+q < next_n and ONE.smaller(least*n)
             and slope.smaller(ONE/100) and mismatch.smaller(ONE))
    return r, n, q, ONE/denom, slope, mismatch, cost, basic


def mark(menu, slot, index, n, delta):
    if menu:
        denom = menu+1
        j, rem = divmod(slot*n, denom)
        beta = PI*slot/denom
        x = PI*rem/denom
        p = slot
    else:
        f = fib(index-2)[0]
        if slot == 1:
            beta, p, j = PI*(ONE-G), 6765, f
        else:
            beta, p, j = PI*G, 10946, n-f
        if (slot+index) % 2 == 1:
            x = residual(index)
        else:
            j -= 1
            x = PI-residual(index)
    if x.smaller(delta*4):
        clip, tau = -1, delta*4
    elif (PI-delta*4).smaller(x):
        clip, tau = 1, PI-delta*4
    else:
        clip, tau = 0, x
    return beta, j, p, clip, tau


def verify(file, fields, rows):
    with Path(__file__).resolve().with_name(file).open(newline="") as f:
        records = csv.reader(f)
        assert next(records) == fields.split()
        for line, row in enumerate(rows, 2):
            got = next(records)
            assert got == [str(v) for v in row], (file, line, row, got)
        assert next(records, None) is None


def audit(details):
    k = 4*10**6
    assert 440000*k*k < 440001*(k*k-220000)
    assert 440001*(4*k+1)*U < PI.lo*2*k*k
    assert PI.hi*k*100 < 79*(4*k-1)*U
    assert PI.hi < 5*U
    assert 100**3+7*100**2+6*100+1 < 100**4//4
    tests, controls, misses = [], [], []
    for menu, first in zip((0, 1, 2, 3, 4, 6, 8), (53, 48, 53, 58, 63, 72, 82)):
        for index in (first-1, first, 90, 91):
            r, n, q, delta, slope, mismatch, cost, basic = conditions(menu, index)
            passed = cost.smaller(ONE/4)
            if not basic or passed != (index >= first):
                misses.append((menu, index))
            if index < 90:
                controls.append([menu, index, n, q, slope.show(), mismatch.show(),
                                 cost.show(), int(basic and passed)])
                continue
            for slot in range(1, r+1):
                beta, j, p, clip, tau = mark(menu, slot, index, n, delta)
                if menu == 0 and clip != (-1)**(index+slot):
                    misses.append(("clip", index, slot))
                assert 1 <= j < n and 0 <= p <= q and j+p < n+q
                assert (delta*3).smaller(tau) and tau.smaller(PI-delta*3)
                ref = exp(-beta*5/4)
                for b in range(2):
                    actual = ref*exp((tau-PI*b)*5/(4*n))
                    if actual.smaller(ref) != bool(b):
                        misses.append(("side", menu, index, slot, b))
                    tests.append([menu, index, slot, b, n, q, j+b, j+p+b,
                                  tau.show(12), actual.show(60, False)])
    verify("tests.csv", "panel index mark b n q return0 return1 target report", tests)
    verify("controls.csv", "panel index n q derivative phase error certified", controls)
    if details:
        print("509 passing indices", [row[1] for row in controls if row[-1]])
        print("509 maximum scaled phase error in billionths", max(row[5] for row in controls))
    print("509 checked", len(tests), "targets and", len(controls), "controls")
    print("509 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
