"""481. Solve in squared brightness, then use scaled time differences."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


UNIT = 1 << 400


class Box:
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        return Box(self.lo+y.lo, self.hi+y.hi)

    def __sub__(self, y):
        return self+(-y)

    def __mul__(self, y):
        p = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Box(min(p)//UNIT, -((-max(p))//UNIT))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return Box(self.lo//d, -((-self.hi)//d))

    def inv(self):
        assert self.lo > 0
        return Box(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def cell(self, m=10**9):
        d = m*self.lo//UNIT
        assert d == m*self.hi//UNIT
        return d

    def inside(self, low, high, scale=1000):
        return low*UNIT < self.lo*scale and self.hi*scale < high*UNIT


def b(x):
    return Box(x*UNIT, x*UNIT)


def root(x):
    def step(v):
        assert 0 < v <= 4*UNIT
        l, r = 0, 2*UNIT
        while r-l > 1:
            m = (l+r)//2
            if m*m > v*UNIT:
                r = m
            else:
                l = m
        return l
    return Box(step(x.lo), step(x.hi)+1)


def atan(d):
    v = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(204))
    high = v+Q(1, 409*d**409)
    return Box(v*UNIT//1, -((-high*UNIT)//1))


PI = b(4)*(atan(2)+atan(3))
ONE, ZERO, HALF = b(1), b(0), b(1)/2


def coefficients(alpha, c, s):
    # Substitute q=alpha+l*h+m*h² into exp(-qh/2)W². Solve for
    # the two vanishing brightness coefficients in ascending order.
    def expand(l, m):
        w1 = -s-s*l
        w2 = -s*m-c*l*l/2-c*l+b(5)*alpha*s/32-c*s*s/8
        t1 = c*w1+c*w1
        t2 = w1*w1+c*w2+c*w2
        return t1-alpha*c*c/2, t2-alpha*t1/2+(alpha*alpha/8-l/2)*c*c

    divisor = (c*s+c*s).inv()
    l = divisor*expand(ZERO, ZERO)[0]
    m = divisor*expand(l, ZERO)[1]
    for residual in expand(l, m):
        assert residual.lo <= 0 <= residual.hi
    assert (-l).inside(0, 1250) and m.inside(0, 2000)
    return alpha, l, m


CB = root(HALF)
A = coefficients(PI/8, root((ONE+CB)/2), root((ONE-CB)/2))
B = coefficients(PI/4, CB, CB)
D = (B[1]-b(2)*A[1])*B[0].inv()
H = (B[2]-b(2)*A[2]-B[1]*D)*B[0].inv()


def verify_guards():
    assert (D-(PI.inv()*b(4)+CB/2)).lo <= 0 <= (D-(PI.inv()*b(4)+CB/2)).hi
    assert A[0].inside(392, 393) and B[0].inside(785, 786)
    assert D.inside(1620, 1630) and H.inside(-1320, -1270)
    assert (-B[1]*B[0].inv()).inside(0, 1530) and (B[2]*B[0].inv()).inside(0, 1100)
    p = Q(1599999, 4)
    h = Q(2501, 10**9)
    assert 1/p < h and (p+Q(1, 4))*796 < 800*p and 796 < 2*p/1000
    assert (1+h/4)*h*(2+2*h)+h/2+8*h**3 < Q(1, 50000)
    assert Q(1, 50000)+2*h*h < Q(68, 10000)
    assert 76*60000-76**3 > 6*10**6*(Q(68, 100)+6*h)
    assert PI.lo > 3*UNIT and 796*2+760 < 3000 and 6000*h < 1
    assert Q(1, 750)+Q(1, 50)+Q(1, 20) < Q(1, 10)
    # Taylor at the approximate crossing, using slightly looser bounds.
    t = Q(126, 100)
    assert 1250+2000*h < 1251 and t**3/6+2*t+Q(29, 10)+Q(85, 100)*t*t+3*t/2 < 10
    assert 101*201+4096 < 25000
    assert 37*68 > 2500 and (25*h*10**6+640)*100 < (1600-512)*68
    assert 392*41 > 16000 and 785*21 > 16000
    assert 153*h < Q(1, 1000)
    rem = (Q(62, 10000)+4*h+2*h*h)*100000/99999
    assert Q(132*153, 10000)+Q(163*11021, 10**6) < 4
    assert rem < Q(63, 10000)
    assert 1327*132 < 1200*162 and rem+Q(12, 10)*h < Q(4, 1000)*(Q(162, 100)-2*h)
    assert 5*(185*4+5+16) < 2*476*4
    # Pure counts, where h' = h/(1+.4h).
    f = Q(2, 5)*h
    assert Q(162, 250)*(1-f)-Q(132, 100)*2*f-Q(126, 10000) > Q(63, 100)
    assert Q(163, 250)+Q(126, 10000) < Q(68, 100)
    assert 796*68*(1+f)**2 < 273*200
    assert 273*10**6 < 6*380**3 and 1001*273 < 2*380**2
    assert t*h+38*h*h < Q(1, 1000)
    assert 25*h*1000 < Q(69, 100)*Q(38, 100)**2 and 1001**2*3 < 31*10**5
    assert 74000*(775+403) < 150*775**2


def reduced(p, sign, s, w):
    alpha, l, m = A if sign == 1 else B
    h = p.inv()
    v = alpha+l*h+m*h*h
    # Time in units of lambda*h. The unknown rate cancels exactly.
    y = v+b(sign*s*3)*h*h*v*v/10000
    assert y.inside(380, 796)
    return y+b(sign*w)*h*h*y*y*y/1250


def trial(n, j, s, w):
    def shift(delta):
        p = b(2*(100*n+delta))/500
        t1, t2 = reduced(p, 1, s, w), reduced(p, -1, s, w)
        difference = t2-t1-t1
        return (b(5)*D*t2-b(2*n)*difference)*difference.inv()/2

    first, rest = [(0, 0), (52, -26), (-52, 26), (30, 30), (-30, -30)][j]
    x, y = shift(first), shift(rest)
    raw = (x+y+y)/3
    correction = b(5)*H*D.inv()/2
    mean, site = raw+correction, x+correction
    counts = [n+(u+HALF).cell(1) for u in (mean, site, raw)]
    row = [n, j, s, w, mean.cell(), site.cell(), *counts]
    return row, mean.inside(-302, 302) and counts == [n, n+(j == 1)-(j == 2), n+2]


def controls(n):
    k, l = b(2*n)/5, b(2*n+2)/5
    a, c = [reduced(k, i, 0, 0) for i in (1, -1)]
    d, f = [reduced(l, i, 0, 0) for i in (1, -1)]
    rate = (l*c-k*f)*f.inv()
    dz = b(2)*(c*d-a*f)*(c*f).inv()
    gap = k*k*dz
    move = (d*d*d).inv()*dz*f*l*l/2
    naive = c*(k*B[0]*(c-a-a)).inv()
    # .38/(k+.4) = 19/[20(n+1)].
    top = 1000*(20*(n+1))**3
    bits = ((top-1)//19**3).bit_length()
    assert 2**(bits-1)*19**3 < top <= 2**bits*19**3
    width = b(300)*k.inv()
    allowed = Box(gap.lo-width.hi, gap.hi+width.hi)
    ok = (rate.inside(399, 401) and allowed.inside(649, 652)
          and move.inside(4200, 4240) and naive.inside(780, 790))
    return [n, rate.cell(), gap.cell(), move.cell(), naive.cell(), bits], ok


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
    verify_guards()
    rows, pairs, misses = [], [], []
    for n, bits in [(10**6, 70), (1346269, 72), (102334155, 91), (10**12, 130), (10**18, 190)]:
        for j in range(5):
            for s in range(-1, 2):
                for w in range(-1, 2):
                    row, ok = trial(n, j, s, w)
                    rows.append(row)
                    if not ok:
                        misses.append(row[:4])
        row, ok = controls(n)
        pairs.append(row)
        if not ok or row[-1] != bits:
            misses.append(('control', n))
    compare('tests.csv', 'n j s w shift first call alone omit', rows)
    compare('controls.csv', 'n rate gap move naive bits', pairs)
    if args.details:
        print('481 errors in call, alone and omit', [sum(r[0] != r[i] for r in rows)
                                                     for i in (6, 7, 8)])
        print('481 timestamp bits', [r[-1] for r in pairs])
    print('481 checked', len(rows), 'reports and', len(pairs), 'controls')
    print('481 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
