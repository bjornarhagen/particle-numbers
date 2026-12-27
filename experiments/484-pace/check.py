"""484. Compare dyadic bounds on peak heights and infer the angle excess."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path
from math import factorial


DEN = 1 << 330


class Interval:
    def __init__(self, low, high):
        assert isinstance(low, int) and isinstance(high, int) and low <= high
        self.low, self.high = low, high

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __add__(self, y):
        return Interval(self.low+y.low, self.high+y.high)

    def __sub__(self, y):
        return self+(-y)

    def __mul__(self, y):
        p = [x*z for x in (self.low, self.high) for z in (y.low, y.high)]
        return Interval(min(p)//DEN, -((-max(p))//DEN))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return Interval(self.low//d, -((-self.high)//d))

    def reciprocal(self):
        assert self.low > 0
        return Interval(DEN**2//self.high, -((-DEN**2)//self.low))

    def positive(self):
        assert self.low > 0 or self.high < 0
        return self.low > 0

    def cell(self, m=10**9):
        v = self.low*m//DEN
        assert v == self.high*m//DEN
        return v


def box(x):
    return Interval(x*DEN//1, -((-x*DEN)//1))


ONE, ZERO = box(1), box(0)
HALF = ONE/2
PAD = Interval(-1, 1)


def atan(x):
    s = sum(F((-1)**i, (2*i+1)*x**(2*i+1)) for i in range(174))
    return Interval(box(s).low, box(s+F(1, 349*x**349)).high)


PI = box(4)*(atan(2)+atan(3))


def exp(x):
    assert max(abs(x.low), abs(x.high)) <= DEN and 3*DEN < factorial(93)
    y = ONE
    for i in range(92, 0, -1):
        y = ONE+x*y/i
    return y+PAD


def log2():
    left, right = 0, DEN
    for _ in range(265):
        mid = (left+right)//2
        if (exp(Interval(mid, mid))-box(2)).positive():
            right = mid
        else:
            left = mid
    return Interval(left, right)


T = box(2)*log2()


def sine():
    x = (T+T)/5
    assert 0 < x.low and x.high < DEN
    real, imag = ONE, ZERO
    for i in range(92, 0, -1):
        real, imag = ONE-x*imag/i, x*real/i
    return imag+PAD


def guards():
    k = 400000
    assert 1386*DEN < T.low*1000 <= T.high*1000 < 1387*DEN
    assert 3141*DEN < PI.low*1000 <= PI.high*1000 < 3142*DEN
    assert 4*k*k > 10**6*(k+3)
    assert exp(box(3)/4).high*46 < 100*DEN
    assert exp(box(69)/100).high*501 < 1000*DEN
    assert exp(box(7)/10).low*497 > 1000*DEN
    assert exp(box(1401)/2000).high*49 < 100*DEN
    assert exp(box(69)/100).low*51 > 100*DEN
    assert k*k > 200000 and 46*29989 > 100*10011
    assert 2*51*999999 > 100*10**6 and 40*3142**2 < 400*10**6
    assert 51**2 < 2*46*40
    assert 3*3142*10**6 < 2*999999*k
    assert 1380*999999 > 43*3142*10000
    assert 1401*1000001+1 < 46*3141*10000
    assert F(5, 2*k)+F(1, 4300) < F(1, 4000)
    assert F(1, 4000)*F(2000, 489) < F(11, 10000)
    assert 11*1000002 < 1379*10000
    assert 10**6 < 2*k*F(138, 100)
    assert 5*(185000+1250+1375+1002) < 472000*2
    assert 184*(46*2*1000001+500) < 50*500*10**6
    for d, v in [(F(6, 25), F(2, 5)), (F(3, 25), F(6, 5))]:
        bounds = [d*d, d**4+(v*d)**2, (3*v*d*d)**2+(v*v*d+d**3)**2,
                  max(d**4+4*v*v*d*d, 3*v*v*d*d)**2+(v**3*d+6*v*d**3)**2]
        assert max(bounds)*16 < 1
    assert 3141-1387-347 > 1401 and 3142+1387+347+1 < 4900
    assert 200+F(2225000, k) < 210*F(999999, 10**6)
    assert (105+F(2500000, k))*(F(46, 100)+F(1, k)) < 100
    assert 51000//2+11 < 26000


def site(n, cap, residual):
    # residual = Delta(T)-.0002s. The two candidate heights are
    # reciprocals of exp(P/2). Compare them directly to 1/2.
    k = box(2*n)/5
    phase = T*k-box(cap)*PI
    assert -1387*DEN < 1000*phase.low and 1000*phase.high < 278*DEN
    for j in range(cap, cap+2):
        angle = box(j)*PI-residual
        wait = angle*box(5)/(2*n)
        assert 1380*DEN < 1000*wait.low and 1000*wait.high < 1401*DEN
        difference = angle-k*T
        assert 10*max(abs(difference.low), abs(difference.high)) < 49*DEN
        if (HALF-exp(wait/2).reciprocal()).positive():
            return j, box(n)*residual*angle.reciprocal()
    raise AssertionError('no stop by cap+1')


def test(r, n, a, s, value):
    cap = 1 << r
    shift = box(s)/5000
    i, x = site(n, cap, value-shift)
    j, y = site(n, cap, (-value/2 if a in (1, 2) else value)-shift)
    total = (x+y+y)/3
    call, alone = n+(total+HALF).cell(1), n+(x+HALF).cell(1)
    row = [r, n, a, s, i, j, total.cell(), x.cell(), call, alone]
    ok = (call == n and alone == n+(a == 1)-(a == 2) and 1000*max(
        abs(total.low), abs(total.high)) < 181*DEN)
    return row, ok and (a != 1 or i == cap+1) and (a != 2 or i == cap)


def pair(r, n):
    cap = 1 << r
    i, x = site(n-1, cap, ZERO)
    j, y = site(n-2, cap, ZERO)
    c, d = n-1+(x+HALF).cell(1), n-2+(y+HALF).cell(1)
    # Factor the height at n-1 out of the subtraction.
    q = box(5*cap)*PI/(4*(n-1))
    gap = box(n)*exp(q).reciprocal()*(ONE-exp(q/(n-2)).reciprocal())
    width = box(75*n)/(2*(n-2)**2)
    bits = (10000*(cap+1)-1).bit_length()
    row = [r, n, i, j, c, d, gap.cell(), bits]
    return row, (i == j == cap and c == n-1 and d == n-2 and bits == r+14
                 and 1000*(gap-width).low > 346*DEN and 1000*(gap+width).high < 347*DEN)


def compare(filename, fields, rows):
    with Path(__file__).resolve().with_name(filename).open(encoding='ascii', newline='') as f:
        got = csv.reader(f)
        assert next(got) == fields.split()
        for i, row in enumerate(rows, 2):
            actual = next(got)
            assert actual == list(map(str, row)), (filename, i, row, actual)
        assert next(got, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    u = sine()
    p, q = box(3)*u/5, (box(3)*u-box(4)*u*u*u)/10
    guards()
    tests, controls, misses = [], [], []
    for r in [18, 24, 32, 40, 58]:
        n = (box(5 << r)*PI*T.reciprocal()/2+HALF).cell(1)
        assert n-2 >= 10**6
        for a, delta in enumerate([ZERO, p, -p, q, -q]):
            for s in range(-1, 2):
                row, ok = test(r, n, a, s, delta)
                tests.append(row)
                if not ok:
                    misses.append(row[:4])
        row, ok = pair(r, n)
        controls.append(row)
        if not ok:
            misses.append(('pair', r))
    compare('tests.csv', 'r n a s j0 j1 shift first call alone', tests)
    compare('controls.csv', 'r n j0 j1 call0 call1 gap bits', controls)
    if args.details:
        print('484 missed counts with all sites and with one',
              sum(t[8] != t[1] for t in tests), sum(t[9] != t[1] for t in tests))
        print('484 different stopping indices', sum(t[4] != t[5] for t in tests))
        print('484 peak budgets in bits', [c[-1] for c in controls])
    print('484 checked', len(tests), 'reports and', len(controls), 'pairs')
    print('484 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
