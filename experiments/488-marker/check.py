"""488. Check the two-height score in scaled units around the golden marker."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path


UNIT = 1 << 300


class Interval:
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        return Interval(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        p = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(p)//UNIT, -((-max(p))//UNIT))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return Interval(self.lo//d, -((-self.hi)//d))

    def inv(self):
        assert self.lo > 0
        return Interval(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def sign(self):
        assert self.lo > 0 or self.hi < 0
        return 1 if self.lo > 0 else -1

    def floor(self):
        down = self.lo*10**9//UNIT
        assert down == self.hi*10**9//UNIT
        return down


def b(x):
    return Interval(x*UNIT//1, -((-x*UNIT)//1))


def root5():
    low, high = 2*UNIT, 3*UNIT
    while high-low > 1:
        m = (low+high)//2
        if m*m > 5*UNIT**2:
            high = m
        else:
            low = m
    return Interval(low, high)


def arc(q):
    x = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(160))
    return Interval(b(x).lo, b(x+Q(1, 321*q**321)).hi)


def fade(t):
    assert max(abs(t.lo), abs(t.hi)) <= 4*UNIT and 8*2**103*UNIT < factorial(103)
    total = ONE
    for i in range(102, 0, -1):
        total = ONE+t*total/(2*i)
    return (total+Interval(-1, 1)).inv()


ONE = b(1)
PI = b(4)*(arc(2)+arc(3))
BETA = (root5()-ONE)/2
T = b(5)*PI*(ONE-BETA)/2
MARK = fade(T)


def check_guards():
    assert 3141*UNIT < 1000*PI.lo <= 1000*PI.hi < 3142*UNIT
    assert 2999*UNIT < 1000*T.lo and T.hi < 3*UNIT and 2*3142 < 40000
    assert fade(b(3001)/1000).lo*1000 > 222*UNIT
    assert 223*UNIT < 1000*MARK.lo <= 1000*MARK.hi < 224*UNIT
    kap = b(25)/16+b(11)*(ONE-MARK)/16-b(17)*T/64
    assert 129*UNIT < 100*kap.lo and 100*kap.hi < 131*UNIT
    k, t, m = 40000, Q(3001, 1000), Q(1001, 1000)
    assert 17*m*t < Q(32, 10)*16
    assert m**3*t*(1+17*m*t/32)+Q(9, 64) < 9
    assert 1000+250*m+Q(12000, k) < 1251 and 3142*1251 < 4*10**6
    assert 1200+105+Q(500, k) < 1400
    assert 9*k+Q(10, 32)+2 < 10*k-10*Q(1, k)
    assert 7*k+1 < 8*k and 18*k+4 < 20*k
    assert Q(42, 10)*(m+1)+Q(k, 10**10) < k*Q(23, 10**5)
    assert 14977*1000 > 5023*1001 and 3142*1001 < k*4000
    assert Q(20, k)+Q(160, 222) < 1 and 3+Q(3, k) < k*Q(3141, 4000)
    assert 3*3142*10001 < 4000*k
    lower = Q(9999, 10000)*(Q(3141, 2000)-Q(3142, 1000)**2/(8*k))-Q(601, 100*k)
    upper = Q(10001, 10000)*Q(3142, 2000)+Q(601, 100*k)
    assert lower**2*100 > 246 and upper**2*100 < 248
    assert Q(121, 8)*Q(10001, 10000) < 16
    assert Q(67, 2*k*k)+Q(10001, 500*k)+Q(16, 222) < Q(74, 1000)
    assert 45*3142*2 < 566*500 and 178*3141*2 > 2200*500
    assert 1290-283-74 > 930 and 1310+283+74 < 1670
    assert 930*4 > 2480 and 1670*5 < 2460*4
    assert 501*20000 < 11*9999*100
    assert 2*(1984+74-1290) < 1550 and 2*(1310+74-615) < 1550


def fibonacci(i):
    if i == 0:
        return 0, 1
    a, c = fibonacci(i//2)
    even, odd = a*(2*c-a), a*a+c*c
    return (odd, even+odd) if i % 2 else (even, odd)


@lru_cache(maxsize=48)
def scaled_peaks(i, d):
    n = d*fibonacci(i)[0]
    assert n >= 100000
    assert (n == fibonacci(i)[0] if d == 1 else
            fibonacci(i+d-1)[0] < n < fibonacci(i+d)[0])
    # n*alpha = d*F_{i-2} + d*(-beta)^i by the alternating error identity.
    drift = b(d)
    for _ in range(i):
        drift = -drift*BETA
    assert 2*max(abs(drift.lo), abs(drift.hi)) < UNIT
    k = b(2*n)/5
    rows = []
    for step in [-1, 0, 1]:
        dt = (b(step)-drift)*PI*k.inv()
        t = T+dt
        ratio = fade(dt)
        peak = MARK*ratio
        kap = b(25)/16+b(11)*(ONE-peak)/16-b(17)*t/64
        x = k*k*(ratio-ONE)+ratio*kap
        e = b(20)*ratio*k.inv()
        rows.append((x-e, x+e))
    return n, k, rows


def score(i, d, noise):
    n, k, peaks = scaled_peaks(i, d)
    # All bounds already scaled by k²/F. A shared bias moves both
    # heights equally and disappears in the adjacent spacing.
    offset = b(noise)*b(4)*MARK.inv()/25
    assert (peaks[0][0]+offset).sign() == 1 and (peaks[2][1]+offset).sign() == -1
    if (peaks[1][1]+offset).sign() < 0:
        pos = 0
    elif (peaks[1][0]+offset).sign() > 0:
        pos = 1
    else:
        return ('', '', '', -1), None, None
    (a, c), (x, y) = peaks[pos:pos+2]
    wide, narrow = (c-x)*k.inv(), (a-y)*k.inv()
    assert narrow.lo > 0
    low, high = (a+offset)*(wide*wide).inv(), (c+offset)*(narrow*narrow).inv()
    if (b(4)*low-ONE).sign() > 0 and (b(4)-b(5)*high).sign() > 0:
        call = 1
    elif (b(4)*high-ONE).sign() < 0 or (b(4)-b(5)*low).sign() < 0:
        call = 0
    else:
        call = -1
    scale = k.inv() if i % 2 and d == 3 else ONE
    return (pos-1, low.floor(), -(-high).floor(), call), low*scale, high*scale


def bits(n):
    return (10*n*n-1).bit_length()


def compare(name, fields, rows):
    with Path(__file__).resolve().with_name(name).open(encoding='ascii', newline='') as source:
        table = csv.reader(source)
        assert next(table) == fields.split()
        for i, row in enumerate(rows, 2):
            found = next(table)
            assert found == list(map(str, row)), (name, i, row, found)
        assert next(table, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    check_guards()
    tests, controls, misses = [], [], []
    for i in range(26, 38):
        bands = ([(37, 46), (3, 11), (63, 65)] if i % 2
                 else [(60, 68), (94, 103), (151, 160)])
        for d, (left, right) in enumerate(bands, 1):
            n = d*fibonacci(i)[0]
            for s in range(-1, 2):
                result, low, high = score(i, d, Q(s, 10))
                tests.append([i, d, n, s, *result])
                if not (result[-1] == int(d == 1) and result[0] == -int(d == 3 and i % 2)
                        and 100*low.lo > left*UNIT and 100*high.hi < right*UNIT):
                    misses.append((i, d, s))
    for i in [26, 27, 36, 37]:
        for d in [1, 2]:
            n = d*fibonacci(i)[0]
            for sign in [-1, 1]:
                result = score(i, d, sign)[0]
                controls.append([i, d, n, sign, *result, bits(n)])
                if not (result[-1] == int((sign == 1) == bool(i % 2))
                        and result[0] == -int(d == 2 and i % 2 and sign < 0)
                        and bits(n) == bits(fibonacci(i)[0])+2*(d-1)):
                    misses.append(('control', i, d, sign))
    compare('tests.csv', 'i d n b offset low high call', tests)
    compare('controls.csv', 'i d n u offset low high call bits', controls)
    if args.details:
        print('488 positive, prior swing and unresolved',
              sum(t[7] == 1 for t in tests), sum(t[4] == -1 for t in tests),
              sum(t[7] == -1 for t in tests))
        print('488 bias control misclassifications', sum(t[7] != int(t[1] == 1) for t in controls))
    print('488 checked', len(tests), 'scores and', len(controls), 'bias controls')
    print('488 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
