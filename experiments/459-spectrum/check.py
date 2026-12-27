"""459. Rebuild all certificates from half Fibonacci angles and dyadic bounds."""
import argparse
import csv
from fractions import Fraction
from math import factorial
from pathlib import Path


UNIT = 1 << 256


class I:
    """Closed interval [lo,hi]/UNIT. Round each operation outwards."""
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        return I(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        ends = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(ends)//UNIT, -((-max(ends))//UNIT))

    def __truediv__(self, n):
        assert isinstance(n, int) and n > 0
        return I(self.lo//n, -((-self.hi)//n))

    def reciprocal(self):
        assert self.lo > 0
        return I(UNIT**2//self.hi, -((-UNIT**2)//self.lo))

    def __abs__(self):
        return I(max(0, self.lo, -self.hi), max(self.hi, -self.lo))

    def display(self):
        cell = (self.lo*10**18)//UNIT
        assert cell == (self.hi*10**18)//UNIT
        return cell


def span(x, y=None):
    if y is None:
        y = x
    return I(int((x*UNIT)//1), -int((-y*UNIT)//1))


def arctan(d):
    first = sum(Fraction((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(160))
    return span(first, first+Fraction(1, 321*d**321))


def root():
    a, b = 2*UNIT, 3*UNIT
    while b-a > 1:
        mid = (a+b)//2
        if mid*mid < 5*UNIT**2:
            a = mid
        else:
            b = mid
    assert a*a < 5*UNIT**2 < b*b
    return I(a, b)


ONE = span(1)
PI = span(4)*(arctan(2)+arctan(3))
BETA = (root()-ONE)/2
THETA = PI*(ONE-BETA)
TIME = span(5)*THETA/2
assert TIME.hi < 3*UNIT
assert 9*(2**101)*UNIT < factorial(101)
REST = I(-1, 1)


def expansion(x, oscillatory=False):
    """Degree 100, on |x|<=2. Tail below one unit by Taylor's inequality."""
    assert abs(x).hi <= 2*UNIT
    real, imag = ONE, span(0)
    for i in range(100, 0, -1):
        if oscillatory:
            real, imag = ONE-x*imag/i, x*real/i
        else:
            real = ONE+x*real/i
    return real+REST, imag+REST


DECAY = expansion(TIME/2)[0].reciprocal()
C = span(17)*TIME/32 - ONE - span(3)*(ONE-DECAY)/4
assert C.lo > 0 and C.hi*64 < UNIT
CT, ST = expansion(THETA, True)
assert abs(CT).hi*5 < 2*UNIT and ST.lo*25 > 23*UNIT


def angles(j, power):
    # F_(3j-2) is odd. A common sign on both columns disappears
    # in every magnitude. The middle argument is pi/2 + residual.
    delta = PI*power/2
    c, s = expansion(-delta if j % 2 else delta, True)
    result = {0: (-s, c)}
    for step, sine in ((1, ST), (-1, -ST)):
        x, y = result[0]
        for k in range(1, 10):
            x, y = x*CT-y*sine, x*sine+y*CT
            result[k*step] = x, y
    return result


def batches():
    old, current, power = 0, 1, ONE
    result = {}
    for j in range(1, 18):
        power = power*BETA*BETA*BETA
        if j >= 9:
            result[j] = (current, angles(j, power))
        old, current = current, old+4*current
    return result


def exact(x):
    return x*10**18//1


def stronger(a, b, q):
    # Is max(a)>max(b)+2q? All input intervals are directed outwards.
    if max(t.lo for t in a) > max(t.hi for t in b)+2*q.hi:
        return True
    assert max(t.hi for t in a) < max(t.lo for t in b)+2*q.lo
    return False


def check_decision(n, start, center, left, right, tail, q):
    # Reason about center wins and neighbor wins as two separate cases.
    # All more distant reports are bounded at once, even when they wrap.
    winner_floor = max(center.lo, left.lo, right.lo)-q.hi
    assert 2*(tail.hi+q.hi) < winner_floor
    residues = set()
    if center.hi+q.hi >= winner_floor:
        residues.add(n % 17)
    if max(left.hi, right.hi)+q.hi >= winner_floor:
        assert 2*(min(left.lo, right.lo)-q.hi) > max(left.hi, right.hi)+q.hi
        a, b = (n-1) % 17, (n+1) % 17
        assert (b-a) % 17 == 2
        residues.add((a+1) % 17)
        residues.add((b-1) % 17)
    assert residues == {n % 17}
    assert [k for k in range(start, start+17) if k % 17 in residues] == [n]


def row(j, l, n, s, amp, base, table):
    d = span(amp)
    x, y = table[l]
    center = abs((ONE-d*d/4)*x + span(5)*C*y/(2*n))
    left, right = [abs(table[l+step][0])*d/2 for step in (-1, 1)]
    tail = amp**2/8
    q = (Fraction(75, n*n)+amp*(Fraction(1625, n)+amp**2/6)
         + max(amp, Fraction(1, base+8))/100)
    check_decision(n, base-8, center, left, right, span(tail), span(q))
    if stronger([left, right], [center, span(tail)], span(q)):
        leader = 1
    elif stronger([center], [left, right, span(tail)], span(q)):
        leader = 0
    else:
        leader = -1
    return [j, l, n, s, center.display(), left.display(), right.display(),
            exact(tail), exact(q), leader]


def cost(pair):
    n, table = pair
    x, y = table[0]
    return abs(x+C*y*span(5)/(2*n))+span(Fraction(75, n*n))


def compare(name, columns, rows):
    path = Path(__file__).resolve().with_name(name+'.csv')
    with path.open(encoding='ascii', newline='') as f:
        actual = csv.reader(f)
        assert next(actual) == columns.split()
        for i, want in enumerate(rows, 2):
            got = next(actual)
            assert got == list(map(str, want)), (name, i, got, want)
        assert next(actual, None) is None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--details', action='store_true')
    verbose = parser.parse_args().details
    seq = batches()
    tests, controls, misses = [], [], []
    for j in range(9, 17):
        base, table = seq[j]
        assert base-8 >= 32768
        for l in range(-8, 9):
            n = base+l
            for s, amp in enumerate((Fraction(0), Fraction(1, 2*n),
                                     Fraction(1, n), Fraction(1, 8))):
                result = row(j, l, n, s, amp, base, table)
                tests.append(result)
                if result[-1] != int(l == 0 and s in (2, 3)):
                    misses.append(('peak', j, l, s, result[-1]))
        end = seq[j+1][0]
        assert end < 5*base
        dark = span(end)*(cost(seq[j])+cost(seq[j+1]))/2
        short = Fraction(78, base)
        long = Fraction(27, base)
        controls.append([j, base, end, dark.display(), exact(short), exact(long)])
        a = 86+9*(j % 2)
        if not (a*UNIT < dark.lo*100 and dark.hi*100 < (a+3)*UNIT):
            misses.append(('dark', j))
        if max(short, long)*100 >= 1:
            misses.append(('grid', j))
    compare('tests', 'j l n s center minus plus tail q leader', tests)
    compare('controls', 'j L N dark short long', controls)
    if verbose:
        print('459 center, side, unresolved:',
              [sum(r[-1] == i for r in tests) for i in (0, 1, -1)])
        print('459 dark bounds in 1e-18 units:', [r[3] for r in controls])
    print('459 checked', len(tests), 'cases and', len(controls), 'pairs')
    print('459 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
