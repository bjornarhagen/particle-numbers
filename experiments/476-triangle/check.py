"""476. Dyadic angles by doubling, folded by alternating half-turn sectors."""
import argparse
import csv
from fractions import Fraction as Fr
from functools import lru_cache
from math import factorial
from pathlib import Path


UNIT = 1 << 270


class I:
    """Closed interval [lo,hi]/UNIT."""
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        return I(self.lo+y.lo, self.hi+y.hi)

    def __sub__(self, y):
        return self+(-y)

    def __mul__(self, y):
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(p)//UNIT, -((-max(p))//UNIT))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return I(self.lo//d, -((-self.hi)//d))

    def inverse(self):
        assert self.lo > 0
        return I(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def __abs__(self):
        return I(max(0, self.lo, -self.hi), max(self.hi, -self.lo))

    def positive(self):
        assert self.lo > 0 or self.hi < 0
        return self.lo > 0

    def cell(self, scale=10**9):
        value = self.lo*scale//UNIT
        assert value == self.hi*scale//UNIT
        return value


def box(v, upper=None):
    if upper is None:
        upper = v
    return I(v*UNIT//1, -((-upper*UNIT)//1))


def arc(q):
    lo = sum(Fr((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(152))
    return box(lo, lo+Fr(1, 305*q**305))


PI = box(4)*(arc(2)+arc(3))
ONE = box(1)
TWO = box(2)
RADIUS = box(5)/2
HALF = ONE/2
REST = I(-1, 1)


def verify_guards():
    # The shutter times are below 10^-6 for the first of both frames.
    t = Fr(1, 10**6)
    k = 400000
    assert k*100 >= 38*2**20
    assert 2*10**8+2*t*10**4*k*k < k*k
    assert 36*10000*6-36**3 > 2*100**3
    assert PI.lo > 3*UNIT and 164+36 < 300
    assert k*10**6*t/2 + 10**6 + Fr(6*10**6, k) + 600*k*t < 4*k
    assert t/4+Fr(1, k)+Fr(6, k*k)+3*t/10000 < 3*t
    assert 77+163 < 300 and 43 < 100
    assert (1+t*t)/k+Fr(18, k*k)+12*t/10000+t*t < Fr(1, 1000)
    assert 10000*(k-18)*5 > (24900+12+10000*t)*2*k
    assert 100*(1+t*t+Fr(18, k)) < 51*(2-Fr(12, 10000)-t)
    cost = Fr(600, 18*k)+Fr(3, 10000)+t/8+Fr(17, 32*k)+3*t*Fr(100, 18)**2
    assert 10000*cost < 5 and 5*Fr(1855, 10000) < 2*Fr(464, 1000)
    assert 2001*11 < k


@lru_cache(maxsize=128)
def timing(index):
    # Shared carrier-free part. Build the order-2 and order-3 sines
    # by adding one angle to itself. Bound all tails before rounding.
    t = ONE/(2**(index+20))
    angle = TWO*t/5
    assert 0 < angle.hi < t.hi and t.hi*100000 < UNIT
    assert 3*UNIT < 10**(5*23)*factorial(23)
    real, imag, exponential = ONE, box(0), ONE
    for r in range(22, 0, -1):
        real, imag = ONE-angle*imag/r, angle*real/r
        exponential = ONE+t*exponential/(2*r)
    c, s = real+REST, imag+REST
    s2 = TWO*s*c
    s3 = s2*c+(c*c-s*s)*s
    correction = box(7)/4-box(17)*t/32-box(3)*(exponential+REST).inverse()/4
    assert 0 < correction.lo and correction.hi <= UNIT
    return t, correction, s2, s3


def angle(n, profile, stress, index, other=False, flat=False):
    t, correction, s2, s3 = timing(index)
    k = box(2*n)/5
    position = k*t
    if not flat:
        assert 2*25*20000*2**(index+20) <= 4*n*n
        if profile in (1, 2):
            amplitude = box(13 if profile == 1 else -13)/50
            profile_shift = s2*amplitude*(-HALF if other else ONE)
        elif profile in (3, 4):
            profile_shift = s3*box(1 if profile == 3 else -1)/10
        else:
            profile_shift = box(0)
        noise = box(stress if index % 2 == 0 else -stress)*t/20000
        position = position+correction*k.inverse()+profile_shift+noise
    # Reflect the odd sectors in multiples of pi/2.
    sector = (TWO*position*PI.inverse()).cell(1)
    fraction = position-box(sector)*PI/2
    return PI/2-fraction if sector % 2 else fraction


def in_window(angle_value, low, high):
    x = box(100)*angle_value
    return (x-box(low)).positive() and (box(high)-x).positive()


def observe(n, profile, stress, max_j, flat=False):
    angles = [angle(n, profile, stress, -1, flat=flat)]
    for j in range(max_j+1):
        a = angle(n, profile, stress, j, flat=flat)
        b = angles[-1]
        angles.append(a)
        inside = in_window(a, 19, 41) and in_window(b, 39, 81)
        diff = abs(a+a-b)
        scale = 2**(j+20)
        if j == 0:
            first = inside, box(scale)*diff
        if inside and (diff-TWO/scale).positive():
            if flat:
                return j
            other = angle(n, profile, stress, j, True)
            linear = RADIUS*(a+other+other)*box(scale)/3
            lost = RADIUS*(a.inverse()+TWO*other.inverse())/3
            return j, first, box(scale)*diff, linear-lost, linear, len(angles)+2
    assert flat, 'no stop by proven limit'
    return -1


def trial(r, sign, profile, stress):
    n = (box(2**19*5)*(box(2**r)*PI+box(3*sign)/10)+HALF).cell(1)
    limit = 0
    while n > 2**(20+limit):
        limit += 1
    j, (inside, start), stop, value, simple, _ = observe(n, profile, stress, limit)
    answer = (value+HALF).cell(1)
    naive = (simple+HALF).cell(1)
    delta = value-box(n)
    row = [r, sign, n, profile, stress, j, start.cell(), stop.cell(), delta.cell(), answer, naive]
    ok = (inside and (box(83)/1000-start).positive() and j == r+3
          and in_window(stop, 248, 262) and (box(301)/1000-abs(delta)).positive()
          and n == answer and n+6 <= naive <= n+7)
    return row, ok


def controls(r):
    n = 1000000 << r
    j, _, stop, value, _, reads = observe(n, 0, 0, r)
    answer = (value+HALF).cell(1)
    flat = observe(n, 0, 0, r+5, True)
    return [r, n, j, reads, stop.cell(), answer, flat], (
        r == j and reads == r+4 and in_window(stop, 262, 263) and answer == n and flat == -1)


def compare(name, fields, expected):
    with Path(__file__).resolve().with_name(name).open(encoding='ascii', newline='') as f:
        actual = csv.reader(f)
        assert next(actual) == fields.split()
        for i, row in enumerate(expected, 2):
            item = next(actual)
            assert item == list(map(str, row)), (name, i, row, item)
        assert next(actual, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    verify_guards()
    tests, pairs, misses = [], [], []
    for r in [2, 4, 8, 12, 20]:
        for sign in [-1, 1]:
            for p in range(5):
                for s in range(-1, 2):
                    row, passed = trial(r, sign, p, s)
                    tests.append(row)
                    if not passed:
                        misses.append(row[:5])
    for r in [0, 1, 4, 8, 16, 24, 32]:
        row, passed = controls(r)
        pairs.append(row)
        if not passed:
            misses.append(('power', r))
    compare('tests.csv', 'r sign n p s j start stop shift call naive', tests)
    compare('controls.csv', 'r n j reads stop call flat', pairs)
    if args.details:
        print('476 alias cases exact, uncorrected errors',
              sum(t[2] == t[9] for t in tests), sum(t[2] != t[10] for t in tests))
        print('476 power-of-two shot counts', [r[3] for r in pairs])
    print('476 checked', len(tests), 'alias cases and', len(pairs), 'controls')
    print('476 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
