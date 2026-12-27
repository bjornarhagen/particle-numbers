"""473. Recover the reciprocal-time shift from the doubled-angle model."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


UNIT = 1 << 336


class Interval:
    """Closed interval with endpoints lo/UNIT and hi/UNIT."""
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, rhs):
        return Interval(self.lo+rhs.lo, self.hi+rhs.hi)

    def __sub__(self, rhs):
        return self+(-rhs)

    def __mul__(self, rhs):
        ends = [a*b for a in (self.lo, self.hi) for b in (rhs.lo, rhs.hi)]
        return Interval(min(ends)//UNIT, -((-max(ends))//UNIT))

    def __truediv__(self, n):
        assert isinstance(n, int) and n > 0
        return Interval(self.lo//n, -((-self.hi)//n))

    def inv(self):
        assert self.lo > 0
        return Interval(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def positive(self):
        assert self.lo > 0 or self.hi < 0, 'unresolved comparison'
        return self.lo > 0

    def floor(self, scale=10**9):
        digit = self.lo*scale//UNIT
        assert digit == self.hi*scale//UNIT
        return digit


def span(v, hi=None):
    if hi is None:
        hi = v
    return Interval(v*UNIT//1, -((-hi*UNIT)//1))


def arctan(d):
    n = 180
    low = sum(Fraction((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    return span(low, low+Fraction(1, (2*n+1)*d**(2*n+1)))


ONE = span(1)
HALF = ONE/2
R = span(5)/2
A = arctan(2)+arctan(3)
D = A.inv()+ONE/4
REST = Interval(-1, 1)


def scalar_checks():
    r = Fraction
    t = r(1, 500000)
    assert 7853*UNIT < 10000*A.lo <= 10000*A.hi < 7854*UNIT
    assert 1001*17 < 1100*16 and t+r(11, 20)*t*t < r(1, 1000)
    assert r(1, 8)+t/24+r(11, 20) < r(68, 100)
    assert r(68, 100)*r(2002, 1000) < 2
    assert r(1, 4)+(r(801, 1000)+t)/8+r(11, 10) < r(3, 2)
    assert 5*1001**2+4*1001*801+801*1000 < 12*10**6
    assert 2+1+1+r(1, 8) < 5 and 3*t < r(4, 1000)
    assert r(78, 100)+t/4+r(45, 10000) < r(7853, 10000)
    assert r(79, 100)-t/4-r(45, 10000) > r(7854, 10000)
    x = r(45, 10000)
    assert x-2*x**3/3 > r(4, 1000)
    assert 1-2*r(6, 1000)**2 > r(999, 1000)
    assert r(1, 200)+5*t+r(1000, 779)+r(1, 2) < r(19, 10)
    assert 6+(r(16, 3)+r(8000, 779))*t+r(2*10**6, 779*785) < 10
    assert r(786, 1000)/(200-t) < r(4, 1000)
    assert r(5, 2)*(r(185, 1000)+r(9, 1000)+10*t+r(1, 800)) < r(49, 100)
    assert (D+ONE/5).hi < 2*UNIT
    assert 20*t < r(16, 1000) and r(1, 5)+10*t < r(21, 100)
    assert r(1001, 1000)*(r(1, 5)+10*t)/r(785, 1000) < r(26, 100)
    assert r(4, 1000)+2*t < r(5, 1000)
    # At a local model crossing k*t is in [.78,.79] and |slope|<=1/4.
    # The reduced angle and the exponential argument are below 10^-5.
    assert 3*UNIT < 10**(5*27)


def brightness(time, omega, correction):
    # 2*omega*time = pi/2 - z, correction = A/time - omega.
    z = span(2)*time*correction
    x = time/2
    assert 0 < z.lo and z.hi*100000 < UNIT
    assert 0 < x.lo and x.hi*100000 < UNIT
    real, imag, exp = ONE, span(0), ONE
    # Horner degree 26. Each tail <=3*(10^-5)^27 before factorials.
    for i in range(26, 0, -1):
        real, imag = ONE-z*imag/i, z*real/i
        exp = ONE+x*exp/i
    v = omega.inv()
    amp2 = (ONE+v*v+(ONE-v*v)*(imag+REST))/2-v*(real+REST)
    return amp2*(exp+REST).inv()


@lru_cache(maxsize=128)
def root(n, slope, s):
    # h = A/time - D - omega. Increasing h decreases time, so the
    # measured signal increases on the bracket.
    k = span(2*n)/5
    omega = k+span(slope)/250

    def high(h):
        correction = D+Interval(h, h)
        time = A*(omega+correction).inv()
        q = k*time
        assert 78*UNIT < 100*q.lo and 100*q.hi < 79*UNIT
        return (brightness(time, omega, correction)+span(s)*time/250-HALF).positive()

    lo, hi = -(UNIT//100), UNIT//100
    assert not high(lo) and high(hi)
    for _ in range(120):
        mid = (lo+hi)//2
        if high(mid):
            hi = mid
        else:
            lo = mid
    h = Interval(lo, hi)
    return h, A*(omega+D+h).inv()


def case(n, j, s, b):
    # Slopes in units of 1/250 at each site.
    amp = (0, 52, -52, 30, -30)[j]
    readings = []
    for camera in range(3):
        slope = -amp//2 if camera and j in (1, 2) else amp
        h, time = root(n, slope, s)
        lag = A*span(b)*(span(250)+span(b)*time).inv()
        readings.append(R*(span(slope)/250+h-lag))
    average = (readings[0]+readings[1]+readings[2])/3
    naive = average+R*D
    counts = [n+(x+HALF).floor(1) for x in (average, readings[0], naive)]
    row = [n, j, s, b, average.floor(), readings[0].floor(), *counts]
    width = span(319)/1000
    ok = (width-average).positive() and (width+average).positive()
    target = [n, n+{1: 1, 2: -1}.get(j, 0), n+(3 if (j, s, b) in ((4, 1, 0), (4, 1, 1)) else 4)]
    return row, ok and counts == target


def controls(n):
    k = span(2*n)/5
    step = ONE/5
    stamp = A*(k+D+step).inv()
    gap = (span(2)/5+root(n+1, 0, 0)[0]-root(n, 0, 0)[0])*A.inv()
    left = (HALF-brightness(stamp, k, D+step))*stamp.inv()
    right = (HALF-brightness(stamp, k+step+step, D-step))*stamp.inv()
    denom = 80000*(n+1)**2
    bits = ((denom-1)//1521).bit_length()
    assert 1521*2**(bits-1) < denom <= 1521*2**bits
    checks = [gap-span(509)/1000, span(51)/100-gap,
              left+span(201)/1000, -left-span(199)/1000,
              right-span(199)/1000, span(201)/1000-right]
    row = [n, stamp.floor(10**25), gap.floor(), left.floor(), right.floor(), bits]
    return row, all(test.positive() for test in checks) and (n < 10**18 or bits > 120)


def compare(filename, columns, expected):
    with Path(__file__).resolve().with_name(filename).open(encoding='ascii', newline='') as stream:
        got = csv.reader(stream)
        assert next(got) == columns.split()
        for i, item in enumerate(expected, 2):
            row = next(got)
            assert row == list(map(str, item)), (filename, i, row, item)
        assert next(got, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    scalar_checks()
    tests, pairs, misses = [], [], []
    f = [0, 1]
    for _ in range(39):
        f.append(f[-1]+f[-2])
    for n in [10**6, f[31], f[40], 10**12, 10**18]:
        for j in range(5):
            for s in range(-1, 2):
                for b in range(-1, 2):
                    row, passed = case(n, j, s, b)
                    tests.append(row)
                    if not passed:
                        misses.append(row[:4])
        row, passed = controls(n)
        pairs.append(row)
        if not passed:
            misses.append(('control', n))
    compare('tests.csv', 'n j s b shift first call alone naive', tests)
    compare('controls.csv', 'n stamp gap left right bits', pairs)
    if args.details:
        print('473 errors by rule (mean, first alone, naive)',
              [sum(r[i] != r[0] for r in tests) for i in (6, 7, 8)])
        print('473 clock bits', [r[5] for r in pairs])
    print('473 checked', len(tests), 'event sets and', len(pairs), 'pairs')
    print('473 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
