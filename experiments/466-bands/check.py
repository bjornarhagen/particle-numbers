"""466. Independent dyadic enclosures via the alternating Fibonacci error."""
import argparse
import csv
from fractions import Fraction
from math import factorial
from pathlib import Path


SCALE = 2**224


def box(x, high=None):
    y = x if high is None else high
    return Bound(x*SCALE//1, -((-y*SCALE)//1))


class Bound:
    """Outward-rounded interval, stored as integers in units of 2^-224."""
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        return Bound(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Bound(min(products)//SCALE, -((-max(products))//SCALE))

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return Bound(self.lo//d, -((-self.hi)//d))

    def inverse(self):
        assert self.lo > 0
        return Bound(SCALE**2//self.hi, -((-SCALE**2)//self.lo))

    def root(self):
        def lower(x):
            assert x >= 0
            a, b = 0, max(x, SCALE)+1
            while b-a > 1:
                m = (a+b)//2
                if m*m > x*SCALE:
                    b = m
                else:
                    a = m
            return a
        return Bound(lower(self.lo), lower(self.hi)+1)

    def power(self, e):
        result = box(1)
        square = self
        while e:
            if e % 2:
                result = result*square
            square = square*square
            e //= 2
        return result

    def magnitude_bound(self):
        return max(-self.lo, self.hi)

    def cell(self):
        d = self.lo*10**12//SCALE
        assert d == self.hi*10**12//SCALE
        return d


def atan(q):
    n = 130
    lo = sum(Fraction((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    return box(lo, lo+Fraction(1, (2*n+1)*q**(2*n+1)))


def exponential(x):
    assert 0 < x.lo and x.hi <= 2*SCALE
    # Degree 96, positive argument. The first discarded term bounds
    # at least half the tail since each following ratio is below 1/2.
    assert SCALE*2**98 < factorial(97)
    result = box(1)
    for i in range(96, 0, -1):
        result = box(1)+x*result/i
    return result+Bound(0, 1)


PI = box(4)*(atan(2)+atan(3))
FIVE = box(5).root()
BETA = (FIVE-box(1))/2
TIME = box(5)*PI*BETA.power(2)/2
DECAY = exponential(TIME/2).inverse()
HEIGHT = box(1)+box(5)*(box(1)-DECAY)/16
SHIFT = box(17)*TIME/32-box(7)/4+box(3)*DECAY/4


def check_constants():
    assert TIME.hi < 3*SCALE and 0 < SHIFT.lo and 64*SHIFT.hi < SCALE
    assert 222*SCALE < 1000*DECAY.lo <= 1000*DECAY.hi < 224*SCALE
    assert 1242*SCALE < 1000*HEIGHT.lo <= 1000*HEIGHT.hi < 1244*SCALE
    assert 45*2*PI.hi*1000 < 5*100*566*SCALE
    assert 16*64 > 1000 and 20*64 > 1000
    assert 1242*1000-582**2 > 900000 and 2180**2-1244*1000 > 900000
    assert 2180-3*582 > 3*140
    # Height, shift, branch and sampled comparison bounds.
    assert 1244+224//16+4 == 1262 and 1244+224//4+8 < 1310
    cos_low = 1-Fraction(751, 1000)**2/2
    assert 1242*cos_low**2-224//16-4 > 620
    assert Fraction(4, 5)-Fraction(4, 5)**3/6 > Fraction(71, 100)
    x = Fraction(751, 1000)
    assert 120*x-20*x**3+x**5 < 120*Fraction(69, 100)
    assert PI.lo*1000 > 3102*SCALE and 71**2-69**2 > 1
    assert 2*81001+30000 < 200000
    assert 2*1262+2 < 3000 and 620*9-1262-2*9 > 470*9
    assert 3*PI.hi**2 < 32*SCALE**2
    assert 2*exponential(box(2)).hi < 15*SCALE
    assert PI.hi**2 < 10*SCALE**2
    assert 80000 < (10000-75)*9 and 4700-75*9 > 4000
    assert 400000 > 582**2
    assert 9*100 < 14*65 and 14**2 > 20
    assert 4*100 < 99*5 and 1/(1-Fraction(4, 99)) < Fraction(105, 100)
    assert 105**2*(1244*8+1) < (1244+900)*8*100**2


def fibonacci(j):
    # Binary powering of the symmetric Fibonacci matrix.
    def multiply(m, n):
        a, b, c, d = m
        e, f, g, h = n
        return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h

    value = 1, 0, 0, 1
    for bit in bin(j)[2:]:
        value = multiply(value, value)
        if bit == '1':
            value = multiply(value, (1, 1, 1, 0))
    return value[1]


def cost(d):
    sites = d*100
    power = 1 << (4*d)
    den = 8000*power*(4*d+1)*sites**(2*d)
    q = 65*power
    minimum = den*(10**6+10*q**2)
    assert minimum >= 10**8
    # Verify (3) by clearing denominators.
    assert (2*q**4*den*300 + 9*(q+1)*den*300*minimum
            + 162002*den*900*minimum < 873*minimum**2)
    assert (sites+1)**(2*d)*100 < (sites-1)**(2*d)*105
    lo, hi = 0, 1
    while 2*fibonacci(hi) < 5*minimum:
        lo, hi = hi, hi*2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 2*fibonacci(mid) >= 5*minimum:
            hi = mid
        else:
            lo = mid
    denom = 100*den
    bits = (denom-1).bit_length()
    noise = (4*fibonacci(hi)**2*denom-1).bit_length()
    return [d, sites, hi, bits, noise], denom


def trial(d, j, l, denom):
    n = fibonacci(j)
    # sqrt(5) F_j beta^j = 1-(-beta^2)^j.
    direction = (-1)**j
    scaled = box(direction)-BETA.power(2*j)
    p = PI*box(2)*scaled*FIVE.inverse()/5
    assert (box(direction)*p).lo*100 > 55*SCALE
    assert p.magnitude_bound()*1000 < 566*SCALE
    pure = box(4)*p-SHIFT
    match = box(direction)*(box(3)*HEIGHT+pure*pure).root()/2
    delta = match+SHIFT-p
    assert delta.magnitude_bound() < 2*SCALE
    assert 4*p.magnitude_bound()*10 < 23*SCALE
    h = Fraction(10*d**5, n)
    assert h <= Fraction(1, 16)
    assert h+7*h*h+6*h**3+h**4 < Fraction(1, 4)

    def away(lost):
        # Difference of two squares from the value at the matched site.
        step = box(lost)*delta/4
        assert (match+SHIFT-step).magnitude_bound()*10 < 23*SCALE
        return step*(box(2)*match-step)

    assert (match+SHIFT).magnitude_bound()*10 < 23*SCALE
    values = [away(2*l), away(8-l)]
    error = Fraction(45*81001, 16*n)
    left, right = values
    sign = right-left if l in (1, 2) else left-right
    passed = (25*denom*error < 1 and left.lo > (1+error)*SCALE
              and right.lo > (Fraction(19, 10)+error)*SCALE and sign.lo > 2*error*SCALE)
    return [d, j, l, delta.cell(), left.cell(), right.cell()], passed


def compare(filename, columns, rows):
    path = Path(__file__).resolve().with_name(filename)
    with path.open(encoding='ascii', newline='') as stream:
        actual = csv.reader(stream)
        assert next(actual) == columns.split()
        for index, expected in enumerate(rows, 2):
            got = next(actual)
            assert got == list(map(str, expected)), (filename, index, expected, got)
        assert next(actual, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    check_constants()
    controls, tests, misses = [], [], []
    for d in range(1, 9):
        row, denom = cost(d)
        if row[2] <= 75 or (controls and row[3] < controls[-1][3]+19):
            misses.append(('cost', d))
        controls.append(row)
        if d in (2, 4, 6, 8):
            for j in range(row[2], row[2]+2):
                for l in range(1, 4):
                    readings, passed = trial(d, j, l, denom)
                    tests.append(readings)
                    if not passed:
                        misses.append(readings[:3])
    compare('controls.csv', 'd sites j bits noise', controls)
    compare('tests.csv', 'd j l D first second', tests)
    if args.details:
        print('466 first Fibonacci indices', [r[2] for r in controls])
        print('466 bits for eta', [r[3] for r in controls])
        print('466 minimum first and second in 1e-12 units',
              [min(r[i] for r in tests) for i in (4, 5)])
    print('466 checked', len(tests), 'masks and', len(controls), 'costs')
    print('466 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
