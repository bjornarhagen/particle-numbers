"""540. Exact arithmetic in Q(√17), alternating tails and direct inequality checks."""
import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 10**12


def margins():
    a, b, c, d = map(Q, (".24", ".192", ".1536", ".12288"))
    assert Q(".30")*Q(".8") == a
    assert Q(".8")*a == b and Q(".8")*b == c and Q(".8")*c == d
    assert a**4+b*b < a*a
    assert 9*a*a*b*b+(c+a**3)**2 < a*a
    assert max(a**4+4*a*c, 3*b*b) < Q(".151")
    # Even dropping the sine-cosine factor works for this amplitude.
    assert Q(".151")**2+(d+6*a*a*b)**2 < Q(".25")**2

    assert Q(16*4, 25)-Q(17, 16) > 1
    assert 4*Q(4, 25) > Q(17, 16*4)+Q(5, 4)**2*Q(4, 25)
    assert Q(1, 2) < Q(13, 20) < Q(17, 16) < Q(11, 10)
    # e > 2.7 by Taylor. Use (2.7)^25 for the tail.
    assert sum(Q(1, factorial(i)) for i in range(6)) > Q("2.7")
    E = Q("2.7")**25
    assert 2*40**3 < (40-18)*E
    assert E > max(12*40**2, 4*3**10*40**2, 100*40**2)
    assert sum(Q(47, 20)**i/factorial(i) for i in range(12)) > Q("1.01")**2/Q(".098")


@dataclass(frozen=True)
class Number:
    x: Q
    y: Q = Q(0)

    def __add__(self, z):
        if isinstance(z, Number):
            return Number(self.x+z.x, self.y+z.y)
        return Number(self.x+z, self.y)

    def __mul__(self, z):
        if isinstance(z, Number):
            return Number(self.x*z.x+17*self.y*z.y, self.x*z.y+self.y*z.x)
        return Number(self.x*z, self.y*z)

    def reciprocal(self):
        norm = self.x**2-17*self.y**2
        return Number(self.x/norm, -self.y/norm)

    def positive(self):
        if self.x*self.y >= 0:
            return self.x > 0 or self.y > 0
        return (self.x > 0) == (self.x**2 > 17*self.y**2)

    def below_integer(self):
        # A floor guess, followed by exact comparisons.
        root = Q(isqrt(17 << 512), 1 << 256)
        z = self*SCALE
        k = floor(z.x+z.y*root)
        assert (z+(-k)).positive() and (z*(-1)+(k+1)).positive()
        return k


def partials(L):
    w = Q(2*L, 5)
    lam = Number(Q(13, 20)) if L else Number(Q(0), Q(1, 4))
    assert lam*lam == Number(Q(17, 16)-w*w)
    # From j=2 onward the magnitudes for A and B each decrease.
    # For A the factor z_j-1 increases by at most (1+.5/.65).
    assert (1+Q(10, 13)) < 3*(Q(13, 20)+Q(3, 4))
    assert Q(13, 20)+Q(1, 2) > w
    A = B = Number(Q(0))
    product = Number(Q(1))
    out = []
    for j in range(22):
        if j:
            product = product*(lam*4+j)
        coeff = product.reciprocal()*Q((-4)**j, factorial(j))
        r = lam+Q(j+1, 2)
        A = A+coeff*(r+Q(-3, 2))
        B = B+coeff*r*(r*r+w*w).reciprocal()
        out.append((A, B))
    return out


def bracket(lower, upper):
    assert (upper+lower*(-1)).positive()
    i = lower.below_integer()
    assert upper.below_integer() == i
    return i, i+1


def value(bounds, rho):
    (A, B), (C, D) = bounds
    return bracket(A+B*rho, C+D*rho)


def compute():
    tests, controls = [], []
    for L in (0, 2):
        data = partials(L)
        low, high = data[21], data[20]
        assert low[1].positive() and (high[0]*(-1)).positive()
        root = bracket(high[0]*(-1)*high[1].reciprocal(),
                       low[0]*(-1)*low[1].reciprocal())
        assert SCALE//4 < root[0] < root[1] < 2*SCALE
        lim = value((low, high), Q(1, 4))
        x, y = (-32, -20) if L else (-12, -7)
        assert x*SCALE < 100*lim[0] and 100*lim[1] < y*SCALE
        for j in range(4, 17, 4):
            A, B = data[j]
            tests.append((L, j, (A+B*Q(1, 4)).below_integer(), *lim))
        for v in (0, 1, 2, 4, 8):
            bounds = value((low, high), Q(v, 4))
            controls.append((L, v, *bounds, *root))
    return tests, controls


def check(name, fields, predicted, details):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert rows == predicted, (rows, predicted)
    if details:
        for row in rows:
            print(name, *row)
    print("540", len(rows), name, "rows checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    opts = cli.parse_args()
    margins()
    tests, controls = compute()
    check("tests.csv", "L J partial low high", tests, opts.details)
    check("controls.csv", "L rho4 low high root_low root_high", controls, opts.details)
