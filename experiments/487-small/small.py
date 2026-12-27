"""Certified small pure launches. Direct polynomial residual in the amplitude."""

import csv
from fractions import Fraction as Q
from math import ceil, floor
from operator import mul
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 210
UNIT = 1 << 160
FRACTION = 1 << 52
DEGREE = 42
R = Q(5, 2)
COUNTS = [*range(5, 16), 20, 21, 30, 34, 37, 38, 40, 50, 55, 64, 89, 100]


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


def step(position, slope, factors):
    """p(r)=sum c_j r^j/UNIT. Primes refer to r on [0,1].

    Denominator A·UNIT converts the integer residual back to
    p″+Hp′/2+H²((k²−1)p+p³). All high powers are included.
    """
    A, B, C, D = factors
    p = [position, slope]
    squared = []
    residual = 0
    for j in range(DEGREE-1):
        row = p[:j+1]
        squared.append(sum(map(mul, row, reversed(row))))
        cube = sum(map(mul, squared, reversed(row)))
        rest = B*(j+1)*p[j+1] + C*p[j] + D*cube
        den = (j+1)*(j+2)*A
        nxt = (-rest + den//2)//den
        p.append(nxt)
        residual += abs(nxt*den + rest)
    # Complete the square and cube beyond the last fitted power.
    for j in range(DEGREE-1, 3*DEGREE+1):
        row = p[:j+1]
        start = max(0, j-DEGREE)
        if j <= 2*DEGREE:
            squared.append(sum(map(mul, p[start:], reversed(row))))
        cube = sum(map(mul, squared[start:], reversed(row)))
        left = B*(j+1)*p[j+1] if j < DEGREE else 0
        value = C*p[j] if j <= DEGREE else 0
        residual += abs(left + value + D*cube)
    return p, sum(p), sum(j*c for j, c in enumerate(p)), residual


def value(poly, r):
    """Horner at r/FRACTION, less than len(poly) units of rounding error."""
    out = 0
    for c in reversed(poly):
        out = c+(out*r)//FRACTION
    return out


def enclose(p, index, H, radius):
    velocity = [4*j*c for j, c in enumerate(p) if j]
    pad = radius+len(p)
    left, right = 0, FRACTION
    sign = 1 if velocity[0] > 0 else -1

    def before(at):
        return sign*value(velocity, at)

    assert before(left) > pad and before(right) < -pad
    while right-left > 1:
        middle = (left+right)//2
        v = before(middle)
        if v > pad:
            left = middle
        elif v < -pad:
            right = middle
        else:
            # If a subdivision point itself nearly hits zero, certify
            # two neighbors before reducing the current bracket.
            half = 1
            while half <= FRACTION:
                u = max(left, middle-half)
                w = min(right, middle+half)
                if before(u) > pad and before(w) < -pad:
                    left, right = u, w
                    break
                half *= 2
            break
    assert before(left) > pad and before(right) < -pad
    time = H*(index+box(Q(left, FRACTION), Q(right, FRACTION)))
    movement = Q(right-left, 4*FRACTION)**2
    amp = Q(abs(value(p, left)), UNIT)
    tol = Q(pad, UNIT)+movement
    assert tol < amp
    return time, box((amp-tol)**2, (amp+tol)**2)


def peaks(n):
    H = Q(5, 8*n)
    h, d = H.as_integer_ratio()
    A = 50*d*d*UNIT**2
    factors = (A, 25*h*d*UNIT**2, 2*h*h*(4*n*n-25)*UNIT**2, 50*h*h)
    position = UNIT
    slope = round(-5*H*UNIT/4)
    assert abs(4*slope+5*H*UNIT) <= 2
    budget = 0
    out = []
    for index in range(floor(12/H)):
        old = slope
        p, position, slope, residue = step(position, slope, factors)
        budget += residue
        # Since Hk=1/4, the velocity residual costs four times the
        # second-order residual. Report the radius in units of 1/UNIT.
        radius = (2+(4*budget+A-1)//A)*2**20
        assert radius*2**42 < UNIT, (n, index, "wave bound")
        assert min(abs(4*old), abs(4*slope)) > radius+DEGREE+1
        if slope*old < 0:
            result = enclose(p, index, H, radius)
            if out:
                assert result[0].lo > out[-1][0].hi
                assert result[1].hi < out[-1][1].lo
            out.append(result)
            if len(out) == n+1:
                return out
    raise AssertionError((n, "time cap"))


def guards(T, F):
    assert T.inside("7.853", "7.855") and F.inside(".0197", ".01971")
    assert (T/4).inside("1.963", "1.964")
    assert Q("1.30")**2*Q(".75") > 1+Q(17, 64)
    assert 3*Q("1.31")**2-1 < Q("4.2")
    assert 2-Q(1, 2)-Q(1, 4) > 0 and (1+Q(1, 4)+Q(1, 8))/4 < 3
    assert Q("1.30")*(1+Q(1, 4)+Q(1, 4)) < 2
    assert decay(Q("12.6")).lo*2**20 > GRID

    def h2(n):
        return 1/((n/R)**2-Q(17, 16))

    tlo, thi = Q("7.853"), Q("7.855")
    lo, hi = Q("1.963"), Q("1.964")
    H = Q(".085")
    assert h2(9) < H and 9*h2(9) < Q(".76")
    assert (1+H/2)**2 <= 1+Q(17, 16)*H
    M = 1+Q("1.5")*H
    assert Q("1.5")-M*M/2 > Q(1, 16)
    assert 17*Q(".76") < 16 and Q(".76")*Q("1.5") < lo
    assert tlo/2 > Q("1.25")+2*M
    assert thi*Q(10, 9)*(1+17*H/32) < Q("9.15")
    assert decay(Q("9.15")/2).lo > Q(".01")*GRID
    H = Q(".0055")
    assert h2(34) < H and 34*h2(34) < Q(".185")
    assert Q(".03")/34 < Q(".001")
    assert Q(".004")+Q(".002") < Q(".01")
    assert thi*Q(35, 34)*(1+17*H/32) < Q("8.12")
    assert decay(Q("8.12")/2).lo > Q(".017")*GRID
    assert Q("1.25")-H*Q(65, 192) > Q("1.24")
    assert 17*thi/32-Q("1.24") < 3
    assert tlo/2-Q("1.25")-2*(1+Q("1.5")*H) > Q(".65")
    assert Q("1.175")*Q(".185") < 2*lo
    before = lo-hi**2/68-Q("1.5")*Q(".185")
    after = lo-Q("1.175")*Q(".185")-(2*hi**2-lo*34/35)/34
    assert min(before, after)*Q(".0197") > Q(".03")


def below(x, y):
    diff = x-y
    assert diff.lo*diff.hi > 0, "unresolved comparison"
    return diff.hi < 0


def read_count(n, pi, F, targets):
    data = peaks(n)
    A = pi/2
    first = data[0][1]
    estimate = R*(A/(1-first)-(pi*pi/8+Q(25, 16))/A)
    early = 0 if below(first, Q(".75")) else estimate.integer()
    lap = bare = -1
    rows = []
    good = True
    for j, (time, value_at_peak) in enumerate(data, 1):
        target = targets[j]
        stall = below(value_at_peak, Q(".01"))
        limited = below(value_at_peak, target)
        flat = below(value_at_peak, F)
        if lap < 0 and (stall or limited):
            lap = 0 if stall else j-1
        if bare < 0 and (stall or flat):
            bare = 0 if stall else j-1
        if j >= n-1 or n in (34, 37, 38, 55):
            rows.append([n, j, time.display(8), value_at_peak.display(10), target.display(10),
                         (value_at_peak-target).display(10), (value_at_peak-F).display(10)])
        if j == n+1:
            good &= limited
        if j == n and n >= 34:
            good &= (n**2*(value_at_peak-F)).inside(0, ".04")
            good &= (n*(value_at_peak-target)).inside(".035", ".041")
    main = [n, first.display(10), (estimate-n).display(), early, lap, bare]
    return main, rows, good


def trials():
    pi = 16*atan(5)-4*atan(239)
    T = R*pi
    F = decay(T/2)
    guards(T, F)
    targets = {j: decay(T/2+T/(4*j)) for j in range(1, max(COUNTS)+2)}
    tests, checks, misses = [], [], []
    for n in COUNTS:
        row, other, good = read_count(n, pi, F, targets)
        tests.append(row)
        checks.extend(other)
        early, lap, bare = row[-3:]
        if not good:
            misses.append(("peak", n))
        if (early == 0) != (n <= 10) or (11 <= n <= 13 and early <= n) or (n >= 20 and early != n):
            misses.append(("early", n))
        if lap != (0 if n < 7 else n):
            misses.append(("lap", n))
        if n >= 34 and bare != n:
            misses.append(("bare", n))
    assert len(tests) == 23 and len(checks) == 225
    print("487 forecast misses", misses)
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
    save("tests.csv", "n first shift early lap bare", tests)
    save("controls.csv", "n j time peak threshold gap flat", controls)
