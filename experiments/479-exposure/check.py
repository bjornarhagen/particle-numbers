"""479. Bound each exposure by endpoint derivatives and invert by integer inequalities."""
import argparse
import csv
from fractions import Fraction as Fr
from math import factorial
from pathlib import Path


UNIT = 1 << 320


class I:
    """Dyadic interval with outward rounding."""
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        return I(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        p = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(p)//UNIT, -((-max(p))//UNIT))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return I(self.lo//d, -((-self.hi)//d))

    def reciprocal(self):
        assert self.lo > 0
        return I(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def floor(self, units=1):
        q = self.lo*units//UNIT
        assert q == self.hi*units//UNIT
        return q

    def above(self):
        assert self.lo > 0 or self.hi < 0
        return self.lo > 0


def box(x, high=None):
    if high is None:
        high = x
    return I(x*UNIT//1, -((-high*UNIT)//1))


def atan(q):
    v = sum(Fr((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(170))
    return box(v, v+Fr(1, 341*q**341))


PI = box(4)*(atan(2)+atan(3))
ONE, ZERO = box(1), box(0)
REST = I(-1, 1)


def verify_guards():
    # Derivative bounds on the product of the two phase factors,
    # then on the weighted factor and the velocity factor.
    q = [Fr(1), Fr(2, 400), Fr(2, 40000)+Fr(2, 400**2),
         Fr(2, 4000000)+Fr(6, 16*10**6)]
    qmax = [1, Fr(1, 200), Fr(1, 10000), Fr(1, 10**6)]
    assert all(x <= y for x, y in zip(q, qmax))
    a, d, h = qmax[1:]
    c1, c2 = Fr(27, 5000), Fr(1, 50000)
    assert Fr(17, 3200) <= c1 and Fr(3, 160000) <= c2
    assert 100*(12+30*a+12*d+h) < 1216
    assert 10*(12+9*(a+c1)+d+c2+2*c1*a) < 121
    assert Fr(81, 100)+Fr(21, 4)+4+Fr(1, 4)+1 < 12
    # Four times the remainder bound above. The first two errors
    # below are on the scale U^2, after integration by parts.
    assert 10000*(Fr(1216, 100*16*4000)+Fr(121, 10*4*400000)) < 2
    assert (6*10000)//8-150 == 7350
    assert 1009**2*7355 < 7500*10**6 < 1011**2*7345
    assert 11*7355*10**12 < 9*7345*1106999**2
    assert 7355 < 2*3680


def endpoints(theta):
    # Evaluate exp(i theta) with |theta|<2 by the complex series.
    # Separately evaluate exp(1/200) and invert. Both tails fit REST.
    assert -2*UNIT < theta.lo and theta.hi < 2*UNIT
    assert 8*2**127*UNIT < factorial(127)
    c, s, growth = ONE, ZERO, ONE
    for r in range(126, 0, -1):
        c, s = ONE-theta*s/r, theta*c/r
        growth = ONE+growth/(200*r)
    return (c+REST, s+REST), (growth+REST).reciprocal()


def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def integrate(poly, u, end, decay=None):
    # Integrate a whole polynomial by the exact terminating series
    # of boundary terms, with coefficient (-1)^r/lambda^(r+1).
    re = ZERO if decay is None else -ONE/200
    im = u+u
    norm = (re*re+im*im).reciprocal()
    inv = re*norm, -im*norm
    coeff = inv
    x, y = end
    if decay is not None:
        x, y = x*decay, y*decay
    real, imag = ZERO, ZERO
    while poly:
        at_one = sum(poly, ZERO)
        change = x*at_one-poly[0], y*at_one
        t, v = mul(change, coeff)
        real, imag = real+t, imag+v
        coeff = mul(coeff, (-inv[0], -inv[1]))
        poly = [box(i)*poly[i] for i in range(1, len(poly))]
    return real, imag


def integral(poly, u, end, decay):
    weighted = [box(c) for c in poly]
    linear = [(box(17*left)-box(5600*right))/3200
              for left, right in zip([0]+poly, poly+[0])]
    cosine, _ = integrate(weighted, u, end)
    _, push = integrate(linear, u, end)
    _, transient = integrate(weighted, u, end, decay)
    return u*u*cosine/2+u*(push+box(3)*transient/4)/100


def refinement(n, u2, c, stress):
    # Find the first power of two exceeding the required ratio.
    need = box(100-9*stress)*u2*c.reciprocal()/10
    b = need.floor().bit_length()
    assert 2**(b-1)*UNIT < need.lo and need.hi < 2**b*UNIT
    assert 3*2**b*UNIT < 1000*u2.lo
    m = c+box(9*stress)*u2/(10*2**b)
    # Bisect N using its defining inequality. No square roots.
    left, right = 0, 2*n
    target = box(7355*n*n)
    while right-left > 1:
        mid = (left+right)//2
        if (box(9000*mid**2)*m-target).above():
            right = mid
        else:
            left = mid
    assert (target-box(9000*left**2)*m).above() and (box(9000*right**2)*m-target).above()
    return b, max(right, 2000000)


def sign_of(c):
    t = box(10000)*c
    return int((t-box(3)).above())-int((-t-box(3)).above())


def trial(j, sign):
    turns = box(2**(j+1))*PI
    n = (box(125)*(turns+box(sign)*PI/2)+ONE/2).floor()
    assert n >= 1000000
    u = box(n)/250
    end, decay = endpoints(box(n)/125-turns)
    c = integral([3, -6, 3], u, end, decay)
    uniform = integral([1], u, end, decay)
    mix = integral([2999998, -5999994, 2999997], u, end, decay)/10**6
    rows, misses = [], []
    for stress, middle in [(-1, 1079), (0, 1053), (1, 1007)]:
        bits, nmax = refinement(n, u*u, c, stress)
        rows.append([j, sign, n, stress, c.floor(10**9), bits, nmax])
        size_ok = (nmax == 2*10**6 if j == 11
                   else middle*n < 1000*nmax < (middle+3)*n)
        if not (7348*UNIT < 10000*c.lo <= 10000*c.hi < 7352*UNIT
                and bits-2*j == (8 if stress <= 0 else 7) and size_ok and n <= nmax <= 2*n):
            misses.append((j, sign, stress))
    flat = uniform*u.reciprocal()
    a, b = sign_of(uniform), sign_of(mix)
    control = [j, sign, n, flat.floor(10**9), mix.floor(10**9), a, b]
    magnitude = box(sign)*flat
    if not (24*UNIT < 100*magnitude.lo <= 100*magnitude.hi < 26*UNIT
            and a == sign and b == (sign if j >= 20 else 1)):
        misses.append(('control', j, sign))
    return rows, control, misses


def compare(filename, header, rows):
    with Path(__file__).resolve().with_name(filename).open(encoding='ascii', newline='') as f:
        values = csv.reader(f)
        assert next(values) == header.split()
        for i, row in enumerate(rows, 2):
            actual = next(values)
            assert actual == list(map(str, row)), (filename, i, row, actual)
        assert next(values, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    verify_guards()
    tests, controls, misses = [], [], []
    for j in [11, 12, 16, 17, 18, 19, 20, 24, 40, 60]:
        for sign in [-1, 1]:
            group, row, problems = trial(j, sign)
            tests.extend(group)
            controls.append(row)
            misses.extend(problems)
    compare('tests.csv', 'j sign n e weighted b N', tests)
    compare('controls.csv', 'j sign n flat mix flat_sign mix_sign', controls)
    if args.details:
        print('479 refinement bits', min(t[5] for t in tests), 'to', max(t[5] for t in tests))
        print('479 negative flat and mixture counts',
              sum(r[5] < 0 for r in controls), sum(r[6] < 0 for r in controls))
    print('479 checked', len(tests), 'refinements and', len(controls), 'controls')
    print('479 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
