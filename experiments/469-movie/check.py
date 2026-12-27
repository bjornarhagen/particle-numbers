"""469. Independent interval replay in count units, without ratio inversion."""
import argparse
import csv
from fractions import Fraction as Fr
from functools import lru_cache
from math import factorial
from pathlib import Path


UNIT = 1 << 232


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
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(p)//UNIT, -((-max(p))//UNIT))

    def __truediv__(self, d):
        assert d > 0 and isinstance(d, int)
        return I(self.lo//d, -((-self.hi)//d))

    def inv(self):
        if self.hi < 0:
            return -((-self).inv())
        assert self.lo > 0
        return I(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def sign(self):
        assert self.hi < 0 or self.lo > 0
        return 1 if self.lo > 0 else -1

    def __abs__(self):
        return I(max(0, self.lo, -self.hi), max(-self.lo, self.hi))

    def floor(self, scale=1):
        assert self.lo*scale//UNIT == self.hi*scale//UNIT
        return self.lo*scale//UNIT


def span(x, y=None):
    y = x if y is None else y
    return I((x*UNIT)//1, -((-y*UNIT)//1))


def arctan(d):
    low = sum(Fr((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(140))
    return span(low, low+Fr(1, 281*d**281))


def golden():
    # Bisect beta directly using beta^2+beta=1.
    lo, hi = 0, UNIT
    while hi-lo > 1:
        x = (lo+hi)//2
        if x*(x+UNIT) > UNIT**2:
            hi = x
        else:
            lo = x
    return I(lo, hi)


def power(x, n):
    answer = ONE
    for _ in range(n):
        answer = answer*x
    return answer


ONE = span(1)
TWO = span(2)
FIVE = span(5)
PI = span(4)*(arctan(2)+arctan(3))
BETA = golden()
GAMMA = PI*BETA*BETA
TIME = FIVE*GAMMA/2
REST = I(-1, 1)
assert 9*2**97*UNIT < factorial(97)


def exp(x):
    assert abs(x).hi <= 2*UNIT
    value = ONE
    for i in range(96, 0, -1):
        value = ONE+x*value/i
    return value+REST


def pair(x):
    # Horner expansion of exp(ix). Through degree 96 the common
    # Taylor bound on |x|<=2 is below one dyadic unit.
    assert abs(x).hi <= 2*UNIT
    a, b = ONE, span(0)
    for j in range(96, 0, -1):
        a, b = ONE-x*b/j, x*a/j
    return a+REST, b+REST


def add(first, second):
    a, b = first
    x, y = second
    return a*x-b*y, a*y+b*x


G = pair(GAMMA)
GG = add(G, G)
FOUR = add(GG, GG)
R89 = -(PI*power(BETA, 11))
C = span(17)*TIME/32-span(7)/4+span(3)*exp(TIME/2).inv()/4


def scalar_checks():
    assert TIME.hi*100000 < 299996*UNIT
    assert abs(C).hi*64 < UNIT and PI.hi*5 < UNIT*16
    assert 2*exp(span(3)/2).hi < 9*UNIT
    assert (21+1+4)*400000+81001*16 < 32*400000
    assert 4+17*5 < 16*6 and (106*10000) < 2000000
    assert PI.lo*100 > 312*UNIT+UNIT//1000
    assert PI.hi*100 < 316*UNIT-UNIT//1000
    assert pair(span(39)/100)[1].lo*100 > 38*UNIT
    assert pair(span(79)/100)[0].lo*10 > 7*UNIT
    assert 4*100 < 11*38 and 2*100 < 3*86 and 86**2 < 7500
    assert 2*501**2 < 1000**2
    assert 44*81*UNIT < 1140*PI.lo
    shift = abs(TIME-span(15)*PI/16)
    bias = (PI*FIVE/128+shift/4)*FIVE/2
    assert bias.hi*1000 < 346*UNIT
    assert 2901*2000000+100002000 < 4000*2000000
    assert 53*10000 < 2000000
    assert 1000*abs(R89).hi < 16*UNIT and 100*abs(FOUR[1]).lo > 99*UNIT
    assert 10000*abs(R89*FOUR[1].inv()).hi < 162*UNIT
    assert (Fr(89*2, 5)+Fr(1, 4))*2000000+996 < 36*2000000
    for amp, rate in ((Fr(81, 5000), Fr(8, 5)), (Fr(1, 4), Fr(2, 5))):
        # Recursive differentiation of p'=i psi' p.
        bounds = [1]
        for j in range(4):
            row = [factorial(j)//(factorial(i)*factorial(j-i)) for i in range(j+1)]
            bounds.append(sum(row[i]*amp*rate**(i+1)*bounds[j-i] for i in range(j+1)))
        assert max(bounds[1:])*4 < 1


@lru_cache(maxsize=512)
def triple(j, n, N, case, site):
    small = PI*power(-BETA, j)
    # At case 4 the four-cycle shift cancels R89 exactly.
    center = pair(TWO*small)
    if case in (1, 2, 3):
        center = add(center, GG if case == 1 else FOUR)
    if case == 5:
        center = add(center, center)
    phase = -(FIVE*C/n)
    local = span(n)
    if case == 3:
        sign = span((1, 0, -1, 0)[site])
        phase = phase+G[1]*sign/2
        local = local+G[0]*sign/4
    if case == 4:
        local = local-span(4)*R89*FOUR[0]*FOUR[1].inv()
    baseline = add(center, pair(phase))
    c, s = pair(PI*local/(4*N))
    return add(baseline, (c, -s))[0], baseline[0], add(baseline, (c, s))[0]


@lru_cache(maxsize=16384)
def cosine(lo, hi):
    x = I(lo, hi)
    assert 0 < x.lo and x.hi < 2*UNIT
    xx = x*x
    y = ONE
    for i in range(96, 0, -2):
        y = ONE-xx*y/(i*(i-1))
    return y+REST


@lru_cache(maxsize=2048)
def count_shift(n, N, l1, l2, m1, m2, r1, r2, use_sum):
    left, y, right = I(l1, l2), I(m1, m2), I(r1, r2)
    factor = TWO*y
    total = left+right
    squared = (left-right)*(left-right)
    weight = TWO*(ONE-y*y)

    def test(offset):
        angle = PI*(span(n)+offset)/(4*N)
        assert 100*angle.lo > 39*UNIT and 100*angle.hi < 79*UNIT
        if use_sum:
            value = factor*cosine(angle.lo, angle.hi)-total
            return value.sign()*y.sign()
        # Compare (x_- - x_+)^2 to 2(1-y^2)(1-cos(2 beta)).
        angle = TWO*angle
        return (squared-weight*(ONE-cosine(angle.lo, angle.hi))).sign()

    a, b = -UNIT, UNIT
    assert test(I(a, a)) == 1 and test(I(b, b)) == -1
    for _ in range(68):
        m = (a+b)//2
        if test(I(m, m)) > 0:
            a = m
        else:
            b = m
    return I(a, b)


def row(j, f, case, stress):
    n = [f, f+1, f+2, f+2, f+89, 2*f][case]
    N = 2*f
    chosen, fallback = span(0), span(0)
    flags = 0
    for site in range(4):
        left, y, right = triple(j, n, N, case, site)
        noise = span(39*stress*y.sign())/(5000*N)
        left, y, right = left+noise, y-noise, right+noise
        use_sum = (abs(y)-ONE/2).sign() > 0
        flags += int(use_sum)
        if stress == 0:
            # True advances lie strictly in range. Without perturbations
            # either inversion gives n+Rs by the addition formulas.
            assert y.sign() in (-1, 1)
            if case == 4:
                exact = -(span(4)*R89*FOUR[0]*FOUR[1].inv())
            elif case == 3:
                exact = G[0]*span((1, 0, -1, 0)[site])/4
            else:
                exact = span(0)
            chosen, fallback = chosen+exact, fallback+exact
        else:
            data = n, N, left.lo, left.hi, y.lo, y.hi, right.lo, right.hi
            chosen = chosen+count_shift(*data, use_sum)
            fallback = fallback+count_shift(*data, True)
    value = chosen/4
    if stress == 0 and case != 4:
        assert value.lo <= 0 <= value.hi
        display = 0
    else:
        display = value.floor(10**9)
    return [j, case, stress, n, flags, display,
            n+(value+ONE/2).floor(), n+(fallback/4+ONE/2).floor()]


def control(j, f):
    a = triple(j, f, 2*f, 0, 0)
    b = triple(j, f+89, 2*f, 4, 0)
    gaps = [span(f)*abs(x-y) for x, y in zip(a, b)]
    allowance = span(53)/f
    passed = 1000*(gaps[1]+allowance).hi < UNIT
    for g in (gaps[0], gaps[2]):
        passed &= (g-allowance).lo > 13*UNIT and (g+allowance).hi < 14*UNIT
    return [j, 2*f, *(g.floor(10**9) for g in gaps)], passed


def compare(file, columns, expected):
    with Path(__file__).resolve().with_name(file).open(encoding='ascii', newline='') as source:
        rows = csv.reader(source)
        assert next(rows) == columns.split()
        for i, item in enumerate(expected, 2):
            got = next(rows)
            assert got == [str(v) for v in item], (file, i, item, got)
        assert next(rows, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    scalar_checks()
    tests, controls, misses = [], [], []
    for j in [31, 32, 35, 36, 40, 41]:
        f, nxt = 0, 1
        for _ in range(j):
            f, nxt = nxt, f+nxt
        for case in range(6):
            for t in range(-1, 2):
                got = row(j, f, case, t)
                tests.append(got)
                branches = {2: 0, 3: 1}.get(case, 4)
                blind = got[3]-t if case == 2 else got[3]
                if got[4] != branches or got[6] != got[3] or got[7] != blind:
                    misses.append(got)
        result, passed = control(j, f)
        controls.append(result)
        if not passed:
            misses.append(('gap', j))
    compare('tests.csv', 'j a t n sum shift call only', tests)
    compare('controls.csv', 'j N left middle right', controls)
    if args.details:
        print('469 exact calls, sum-only errors',
              sum(r[3] == r[6] for r in tests), sum(r[3] != r[7] for r in tests))
        print('469 largest displayed absolute shift in 1e-9', max(abs(r[5]) for r in tests))
    print('469 checked', len(tests), 'frame sets and', len(controls), 'gaps')
    print('469 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
