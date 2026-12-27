"""Early squared-slope inverse, noise tests and failure controls."""

import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 224
R = Q(5, 2)
CEILINGS = (10**6, 2*10**6, 10**8)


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


def guards(pi):
    N = 10**6
    t = Q(2, N)
    assert (pi*R/4).inside("1.963", "1.964")
    assert Q("1.963")-Q(1, N) > Q("1.96")
    assert (N/R+Q(1, 4))*Q("1.964")/N < Q(".8")
    y = Q(5, 4)
    assert (Q(17, 16)+y*y)*y < 4 and Q(17, 16)+3*y*y < 6
    assert 1+t+2*t*t < Q("1.01")
    assert Q(17, 64)/6+t/128 < Q(".05")
    assert 1+t/8+2*t < Q("1.01") and 6*Q("1.01")+Q(1, 2) < 7
    assert Q(".05")+Q(1, 24)+Q(7, 2) < Q("3.6")
    assert Q("1.01")+Q("3.6")*t**3 < Q("1.02")
    assert Q("3.6")*Q("2.04")+t/64 < 8
    # Decreasing as a function of the squared slope.
    assert 1-Q(".8")**2/6 > Q(".89")
    assert Q(5, 32)+Q(1, 8) < Q(".29")
    assert Q(5, 32*6)+(Q(1, 2)+Q(2, 6))/8 < Q(".14")
    assert 1-Q(".8")**2/2-t-t*t*Q(".29") > Q(".67")
    assert 1+t+Q(".29")*t*t < Q("1.01")
    assert Q(".89")/2-t/6-Q(".14")*t*t > Q(".444")
    assert Q(".5")+t/6+Q(".14")*t*t < Q(".501")
    assert 2*Q(".67")*Q(".444")*Q("1.96")**2 > Q("2.25")
    assert 2*Q("1.01")*Q(".501")*4 < Q("4.1")
    assert Q(".001")+Q(64, N) < Q(".0005")*Q("2.25")
    assert Q(".0005")/Q(".15") < Q(".0034")
    assert R*(Q(".185")+Q(".0034")) < Q(".5")
    assert ((R/4)**3*Q(11, 32))**2*Q(12, 5) < Q(".131")**2
    assert Q(".4")-Q(".131")-Q(".0034") > Q(".26")
    assert Q(".25")**2+Q(".0005") < Q(".26")**2
    # Failures of two sites, larger noise, clocks, and omitted force.
    assert Q("2.25")*Q(".0192") > Q(128, N)
    assert Q("4.1")*Q(".48")+Q(128, N) < 2
    assert t/24+Q(1, 6)+Q(".14")*t < Q(".17")
    assert Q(".17")*Q("2.04")+1+t/4 < 2
    assert -2+Q(".48")*Q("1.964")**2+2*t+Q(160, N) < Q("-.14")
    assert (Q(1, 16)-Q(".28")**2+Q(".2")**2)*Q("1.963")**2 > Q(160, N)
    assert Q(".0009")+Q(64, N) < Q(".001")


def picture(time, p, force=True):
    v = time*p
    z = -v*v
    assert z.lo > -Q(".64")*GRID
    cos = sinc = u = w = box(1)
    for j in range(1, 21):
        u = u*z/(2*j*(2*j-1))
        w = w*z/(2*j*(2*j+1))
        a, b = cos, sinc
        cos, sinc = cos+u, sinc+w
    cos, sinc = Box(a.lo, cos.hi), Box(b.lo, sinc.hi)
    value = cos-time*sinc
    if force:
        value += time*time*(5*sinc/32-cos*sinc*sinc/8)
    return value*value


def estimate(time, slope, b, N):
    report = picture(time, slope)+Q(9*b, 10000*N**2)
    lo, hi = Q(0), N/R+Q(1, 4)
    if report.lo > picture(time, lo).hi:
        return box(lo), True
    if report.hi < picture(time, hi).lo:
        return box(hi), True
    assert picture(time, lo).lo > report.hi and picture(time, hi).hi < report.lo
    for _ in range(96):
        mid = (lo+hi)/2
        difference = picture(time, mid)-report
        if difference.hi < 0:
            hi = mid
        else:
            assert difference.lo > 0
            lo = mid
    return box(lo, hi), False


def cases(N):
    # Number of sites, count, harmonic and signed amplitude.
    return [(3, 1, 3, Q("-.1")), (3, 1, 2, Q(".26")), (3, 2, 2, Q("-.26")),
            (3, 832040, 1, Q(0)), (3, N-1, 3, Q(".1")), (3, N, 2, Q(".26")),
            (4, 0, 2, Q(".26")), (4, 0, 1, Q(0)), (4, 1, 2, Q("-.26"))]


def grid(sites, n, mode, amplitude):
    cosines = [1, Q(-1, 2), Q(-1, 2)] if sites == 3 else [1, 0, -1, 0]
    return [abs((n+mode*amplitude*cosines[j*mode % sites])/R) for j in range(sites)]


def test(time, N, a, case, b):
    sites, n, ell, amplitude = case
    slopes = grid(*case)
    if not b:
        h = sum(slopes)/sites
        mean, first = R*h-n, R*slopes[0]-n
        shifts = floor(mean*10**9), floor(first*10**9)
        raw = round(R*h)
        call = 0 if sites == 4 and h < Q(".26") else raw
        clips = 0
    else:
        results = {p: estimate(time, p, b, N) for p in set(slopes)}
        readings = [results[p][0] for p in slopes]
        clips = sum(results[p][1] for p in slopes)
        h = sum(readings)/sites
        shifts = (R*h-n).down(), (R*readings[0]-n).down()
        raw = (R*h).nearest()
        off = h-Q(".26")
        assert off.hi < 0 or off.lo > 0
        call = 0 if sites == 4 and off.hi < 0 else raw
    return [N, a, b, sites, n, *shifts, call, raw, clips]


def failures(time, N):
    def reading(count, delta):
        return picture(time, (count+2*delta)/R)

    gaps = [reading(1, d)-reading(2, -d) for d in (Q(".24"), Q(".26"), Q(0))]
    gaps.append(reading(1, 0)-picture(time-Q(1, N**2), 2/R))
    gaps.append(picture(time, Q(".28"))-picture(time, Q(".2"), False))
    return [N*N*x for x in gaps]


def trials():
    pi = 16*atan(5)-4*atan(239)
    guards(pi)
    tests, controls, misses = [], [], []
    for N in CEILINGS:
        time = pi*R/(4*N)
        for a, case in enumerate(cases(N)):
            n = case[1]
            for b in (-1, 0, 1):
                row = test(time, N, a, case, b)
                tests.append(row)
                if row[-3:] != [n, n+int(a == 6), 4*int(a == 7 and b == 1)]:
                    misses.append(("reading", N, a, b))
        gaps = failures(time, N)
        controls.append([N, *(v.down() for v in gaps)])
        bounds = [(".073", ".075"), ("-.075", "-.073"), ("1.84", "1.86"),
                  ("-.16", "-.14"), (".092", ".094")]
        for value, window in zip(gaps, bounds):
            enlarged = value+box(Q(-128, N), Q(128, N))
            if not enlarged.inside(*window):
                misses.append(("bound", N, window))
    assert len(tests) == 81 and len(controls) == 3
    print("472 forecast misses", misses)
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
    save("tests.csv", "N a b sites n average first call raw clips", tests)
    save("controls.csv", "N left right pure clock force", controls)
