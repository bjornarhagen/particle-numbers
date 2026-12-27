"""Three-site cubic-shutter inverse and explicit calibration controls."""

import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 300
T, R = Q(1, 10000), Q(5, 2)
COUNTS = (10**12, 10**13, 10**14, 10**15, 10**16, 10**18)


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

    def sqrt(self):
        return Box(isqrt(self.lo*GRID), isqrt(self.hi*GRID)+1)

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


def moments():
    terms = [Q(1)]
    for j in range(1, 19):
        terms.append(-terms[-1]*T/(2*(j+4)))
    integral = box(sum(terms[:-1]), sum(terms))
    leading = Q(3, 2)/T**2
    velocity = leading-2/T
    full = velocity+Q(21, 32)-3*integral/16
    assert full.inside(149980000, 149980001)
    remainders = [abs(Q(3, 16)*z) for z in terms[1:]]
    return full, remainders, (leading, velocity, velocity+Q(15, 32))


def guards():
    k = Q(4*10**11)
    u = Q("1.000001")
    C0, C1 = Q(149980000), Q(149980001)
    assert k/(k-Q(1, 4)) < u and 1+Q(2, 5)/k < u and 1-Q(1, 4)/k > Q(".999999")
    # H=exp(2ir). First three absolute derivatives by direct differentiation.
    r3 = Q(17, 64)*T**3
    r1, r2 = r3/2, r3
    assert 2*r3+12*r1*r2+8*r1**3 < T**3
    assert 2*r2+4*r1*r1 < T**3
    assert T+T**3+6*T**4 < 1
    assert Q(21, 32)+1+Q(1, 4) < 2
    assert Q(5, 64)+Q(17, 16)+Q(17, 128)+Q(1, 4) < 2
    assert 2*T+2*T**3 < 1 and T/64+T**3/16 < 1
    assert 1+3*4+3*12+24 == 73 and 4+2*12+24 == 52
    assert Q(3, 2)*u**4/(k*T**4) < 37501
    assert 73*u**3/16 < 5 and 125*u**3/(8*k*T**3) < 41
    assert u*u/(2*T) < 5001 and 9*u/T < 90001
    assert (Q(1, 2)+Q(1, 16)/k)*u*u < 1
    assert 81000+37501+5+41+5001+90001+1 < 220000
    assert 220000 < Q(".0015")*C0
    # Calibration and the shared measurement budget.
    assert (Q(".0115")*u*u+Q(".001"))/(1-Q(".001")/k) < Q(".013")
    assert 4*Q(".51")**2*(1-Q(".013")/k)**3 > 1
    assert Q(".013")*u*Q(".51") < Q(".0067")
    assert R*(Q(".185")+Q(".0067")) < Q(".48")
    assert C0/(u*u)-220000/k > 140000000
    assert C1*u*u+220000/k < 160000000
    assert 140000000-2*10**5/k > 10**8
    assert 10**6 < C0/100 and 10**5 < C0/1000
    # Exact diameter, uniform noise and imperfect shutter.
    assert 2*Q(".016")/u**3 > Q(".031") > Q(".003")
    assert Q(".79") < 2/R-Q(".0015")*(1+u**3)
    assert u*(1+u)/R+Q(".0015")*(1+u**3) < Q(".81")
    assert Q(5, 2)-30/(8*k*T)-11*T/2-4*T*T > Q("2.49")
    assert (C1+220000/k)*T*T < Q("1.501")
    assert Q(".989")*4/R > Q(".81")*C1*T*T
    assert Q(".008")+Q(".0015") < Q(".01")
    assert Q(3, 2)/T**2 < C0*Q("1.001")**2
    assert R*Q("1.001")*Q(".51")*Q(".0015") < Q(".002")


def cosine(phase, pi):
    turns = (box(phase)/(2*pi)).integer()
    x = phase-2*turns*pi
    assert x.inside("-3.15", "3.15")
    z = -x*x
    total = term = box(1)
    for j in range(1, 47):
        term = term*z/(2*j*(2*j-1))
        old, total = total, total+term
    return Box(old.lo, total.hi)


def stress(n, a, b, C):
    ell, amp = [(1, 0), (2, 26), (2, -26), (3, 10), (3, -10)][a]
    k = n/R
    slopes = [Q(ell*amp, 100*R)*v for v in
              ([1, 1, 1] if ell == 3 else [1, Q(-1, 2), Q(-1, 2)])]
    if b == 0:
        mean, first = R*sum(slopes)/3, R*slopes[0]
        row = [n, a, b, floor(mean*10**9), floor(first*10**9), n+round(mean), n+round(first)]
        return row, abs(mean) < Q(".312")
    used = C*(1-Q(".0008")*b/k)
    estimates = []
    for d in slopes:
        report = Q(1, 2)+C/((k+d)**2)+Q(".008")*b*C/(k**3)
        estimates.append(R*(used/(report-Q(1, 2))).sqrt())
    avg, first = sum(estimates)/3, estimates[0]
    row = [n, a, b, (avg-n).display(), (first-n).display(), avg.integer(), first.integer()]
    return row, (avg-n).inside("-.312", ".312")


def controls(n, pi, C, bounds, models):
    k = n/R
    step = C/(100*k**3)
    bits = 0
    while GRID > step.lo*2**bits:
        assert GRID > step.hi*2**bits
        bits += 1
    for order, value in enumerate(bounds):
        if value*k*1000*GRID <= C.lo:
            break
        assert value*k*1000*GRID > C.hi
    else:
        raise ArithmeticError("Need another moment")
    centers = [n*((box(model)/C).sqrt()-1) for model in models]
    leading, velocity, start = [v+box(Q("-.002"), Q(".002")) for v in centers]
    if n < 10**14:
        works = start.inside("-.5", ".5")
    else:
        works = start.hi < Q("-.5")*GRID
    phase = 2*k*T
    tail = -12*k**3*(1-cosine(phase, pi))/(phase**4*C)
    row = [n, bits, order, *(x.display() for x in centers), tail.display(15)]
    good = (leading.lo > 10**7*GRID and velocity.hi < -1000*GRID and works
            and tail.inside(-Q(".000251")*10**12/n, 0))
    return row, good


def trials():
    pi = 16*atan(5)-4*atan(239)
    C, bounds, models = moments()
    guards()
    tests, checks, misses = [], [], []
    for n, bits in zip(COUNTS, [96, 106, 116, 126, 135, 155]):
        for a in range(5):
            for b in (-1, 0, 1):
                row, ok = stress(n, a, b, C)
                tests.append(row)
                if not ok or row[-2:] != [n, n+int(a == 1)-int(a == 2)]:
                    misses.append(("stress", n, a, b))
        row, ok = controls(n, pi, C, bounds, models)
        checks.append(row)
        if not ok or row[1:3] != [bits, 2 if n == 10**18 else 1]:
            misses.append(("controls", n, row))
    assert len(tests) == 90 and len(checks) == 6
    print("480 calibration constant, billionths", C.display())
    print("480 forecast misses", misses)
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
    save("tests.csv", "n a b shift first call alone", tests)
    save("controls.csv", "n bits order leading velocity start tail", controls)
