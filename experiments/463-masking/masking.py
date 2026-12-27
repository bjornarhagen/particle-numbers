"""463. Build the phase difference as a product of real Laurent factors."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**224
MISSES = []


class Bound:
    """Closed intervals on the grid of multiples of 1/W."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        rhs = bound(other)
        return Bound(self.lo+rhs.lo, self.hi+rhs.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        rhs = bound(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (rhs.lo, rhs.hi)]
        return Bound(min(ends)//W, -(-max(ends)//W))

    __rmul__ = __mul__

    def __truediv__(self, other):
        rhs = bound(other)
        assert rhs.lo > 0
        return self*Bound(W**2//rhs.hi, -(-W**2//rhs.lo))

    def __abs__(self):
        assert self.lo > 0 or self.hi < 0
        return self if self.lo > 0 else -self

    def sqrt(self):
        return Bound(isqrt(self.lo*W), isqrt(self.hi*W)+1)

    def between(self, a, b):
        return Q(a)*W < self.lo and self.hi < Q(b)*W

    def down(self):
        cell = self.lo*10**12//W
        assert cell == self.hi*10**12//W
        return cell

    def up(self):
        return -(-self).down()


def bound(x):
    if isinstance(x, Bound):
        return x
    val = Q(x)*W
    return Bound(val//1, -(-val//1))


def atan(d):
    assert d**161 > W
    return bound(sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(80)))+Bound(-1, 1)


def exponential(x):
    assert x.between(-2, 0) and 2**121*W < factorial(121)
    total = term = bound(1)
    for j in range(1, 121):
        term = term*x/j
        total += term
    return total+Bound(-1, 1)


def sine(x):
    assert x.between(-8, 8) and 8**163*W < factorial(163)
    total = term = x
    for j in range(3, 162, 2):
        term = -term*x*x/(j*(j-1))
        total += term
    return total+Bound(-1, 1)


PI = 16*atan(5)-4*atan(239)
ALPHA = (3-bound(5).sqrt())/2
GAMMA = PI*ALPHA
R = Q(5, 2)
A = exponential(-R*GAMMA/2)
B = 1+5*(1-A)/16
C = -1+17*R*GAMMA/32-3*(1-A)/4
SINES = {j: abs(sine(j*GAMMA)) for j in range(1, 7)}


def verify_constants():
    assert PI.between("3.14", "3.142") and A.between(".222", ".224")
    assert C.between(0, Q(1, 64)) and B.between("1.242", "1.244")
    for j, v in SINES.items():
        assert v.between(Q(1, 2*j), 1)
    q, c, b = Q("2.3"), Q(1, 64), Q("1.244")
    assert (q**3/6+c*q*q/2)*2*(q+c) < 10
    assert q*q*(b+c*c+Q(".224")/4) < 7
    assert Q(17, 10**7)+q*c/2 < 1
    assert Q(9, 8)*81001/20000000 < Q(1, 200) == 1/(32*R**2)
    assert 4*Q(".566") < q
    assert 3*b/4+(4*Q(".566")+c)**2/4 < Q("1.5")**2
    assert Q("1.5")+c < 2 and Q("1.11")**2 < Q("1.242") < b < Q("1.12")**2
    assert Q("1.12")+c < 2 and 4*Q(".566")+c-Q("1.11") < 2
    h = Q(1, 16)
    assert h+7*h*h+6*h**3+h**4 < Q(1, 4)
    assert Q("2.24")**2 > 5 and 2/(Q("2.24")+Q(".5")) > Q(1, 2)
    assert Q("3.14")/(R*(Q("2.24")+Q(1, 200))) > Q(".55")
    assert Q("2.236")**2 < 5 and Q("3.142")/(R*(Q("2.236")-Q(1, 200))) < Q(".566")


def plus(z, w):
    return z[0]+w[0], z[1]+w[1]


def product(z, w):
    a, b = z
    x, y = w
    return a*x-b*y, a*y+b*x


def conj(z):
    return z[0], -z[1]


def square(z):
    return z[0]**2+z[1]**2


def site(r, b):
    u = (Q(0), Q(r), Q(r, 1024))[b]
    z = ((1-u*u)/(1+u*u), 2*u/(1+u*u))
    assert square(z) == 1
    return z


def witness(m, b, d, k):
    sites = [site(r, b) for r in range(1, m+1)]
    poly = {0: (Q(1), Q(0))}
    for z in sites:
        factor = {-1: product(z, (Q(-1, 2), 0)), 0: (1, 0),
                  1: product(conj(z), (Q(-1, 2), 0))}
        new = {}
        for i, a in poly.items():
            for l, v in factor.items():
                new[i+l] = plus(new.get(i+l, (0, 0)), product(a, v))
        poly = new
    mean, imag = poly[0]
    assert imag == 0 and mean > 0
    h = {l: (-x/mean, -y/mean) for l, (x, y) in poly.items()}
    h[0] = (0, 0)
    assert all(h[-l] == conj(v) and square(v) <= 1 for l, v in h.items())
    for z in sites:
        # Evaluate H(z) as two polynomials in z and conjugate(z).
        acc = (0, 0)
        for sign, arg in ((1, z), (-1, conj(z))):
            power = (1, 0)
            for l in range(1, m+1):
                power = product(power, arg)
                acc = plus(acc, product(h[l*sign], power))
        assert acc == (1, 0)
    mass = sum(square(x) for x in h.values())
    total = sum(bound(square(h[l])).sqrt()*max(1, (l/R)**4)/SINES[l]
                for l in range(1, m+1))
    cost = 2*abs(d)*total/k
    assert cost.hi < (8*m**6/k)*W
    if cost.lo >= W*Q(".001"):
        MISSES.append((m, b, "cost"))
    else:
        assert cost.hi < W*Q(".001")
    return m, b, mean.numerator, mean.denominator, mass.numerator, mass.denominator, cost.up()


def control(j, fib, expected):
    n = fib[j]
    k = n/R
    p = k*PI*(n*ALPHA-fib[j-2])
    assert abs(p).between(".55", ".566")
    sign = 1 if p.lo > 0 else -1
    u = 4*p-C
    d = C-p+sign*((3*B+u*u)/4).sqrt()
    assert abs(d).between(0, 2) and abs(p+d).between(0, "2.3")
    target = C+sign*B.sqrt()
    assert abs(target-p).between(0, 2) and abs(target-4*p).between(0, 2)
    gap = Q(9, 8)*81001/k
    grid = bound(2)/(k*SINES[6])
    m = 0
    while k >= max(20000000, 128*(m+1)**6):
        m += 1
    if m != expected:
        MISSES.append((j, "m", m))
    if (gap < Q(".005")) != (j > 38):
        MISSES.append((j, "gap"))
    if grid.lo >= Q(".000001")*W:
        MISSES.append((j, "grid"))
    else:
        assert grid.hi < Q(".000001")*W
    # Grid sweep. The values below are on the k² scale for both counts.
    assert k > max(10**7, 128*6**6)
    pure = (B-u*u)/4
    other = B-(p-C)*(p-C)
    assert (pure+bound(Q(81001, 8)/k)).hi < 0
    assert (pure-bound(Q(81001, 8)/k)).lo > Q("-1.4")*W
    assert (other-bound(81001/k)).lo > 0
    v = k*abs(sine((p+2*sign)/k))
    assert v.lo > Q("2.54")*W
    hi = B-(v-C)*(v-C)+C*C+C/4+81000/k
    assert hi.hi < Q("-3.5")*W
    return (j, n, m, d.down(), -(-gap*10**12//1), grid.up()), d, k


def save(path, header, rows):
    with (HERE/path).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify_constants()
    fib = [0, 1]
    while len(fib) <= 64:
        fib.append(fib[-1]+fib[-2])
    tests, controls = [], []
    for j, expected in [(38, 0), (39, 7), (40, 8), (48, 15), (64, 56)]:
        row, d, k = control(j, fib, expected)
        controls.append(row)
        if j == 39:
            tests.extend(witness(m, b, d, k) for m in range(1, 7) for b in range(3))
    assert len(controls) == 5 and len(tests) == 18
    save("controls.csv", "j n sites d gap grid", controls)
    save("tests.csv", "m b mean_num mean_den power_num power_den cost", tests)
    print("463 certified 18 masks and five count pairs")
    print("Forecast misses", len(MISSES), MISSES)
