"""Check the field equations symbolically and reconstruct every camera interval."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALE = 2**202


class Polynomial:
    """Monomials in time harmonics, i, A, c, unit phases, slopes and curvatures.

    Powers of the two phases may be negative since conjugation inverts them.
    Keep the common spatial carrier out of the symbols.
    """
    def __init__(self, terms):
        self.data = {}
        for row, value in terms:
            z = list(row)
            if z[1] % 4 >= 2:
                value = -value
            z[1] %= 2
            key = tuple(z)
            self.data[key] = self.data.get(key, 0)+value
        self.data = {k: v for k, v in self.data.items() if v}

    def __add__(self, other):
        return Polynomial([*self.data.items(), *poly(other).data.items()])

    __radd__ = __add__

    def __neg__(self):
        return Polynomial((k, -v) for k, v in self.data.items())

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        return Polynomial(([x+y for x, y in zip(i, j)], a*b)
                          for i, a in self.data.items() for j, b in poly(other).data.items())

    __rmul__ = __mul__

    def conjugate(self):
        return Polynomial(([-j, -i, a, c, -p, -q, r, s, u, v], w)
                          for (j, i, a, c, p, q, r, s, u, v), w in self.data.items())

    def mode(self):
        return Polynomial((key, key[0]*val) for key, val in self.data.items())

    def derivative(self, time):
        out = []
        for key, val in self.data.items():
            if time:
                out.append((key, -key[2]*val*Q(1, 2)))
                if key[3]:
                    z = list(key)
                    z[3] -= 1
                    out.append((z[:], key[3]*val*Q(17, 32)))
                    z[2] += 1
                    out.append((z, -key[3]*val*Q(3, 8)))
            for i in (0, 1):
                sign = -1 if i and time else 1
                if key[4+i]:
                    z = list(key)
                    z[1] += 1
                    z[6+i] += 1
                    out.append((z, sign*key[4+i]*val))
                if key[6+i]:
                    z = list(key)
                    z[6+i] -= 1
                    z[8+i] += 1
                    out.append((z, sign*key[6+i]*val))
                assert key[8+i] == 0, "higher phase derivatives not used"
        return Polynomial(out)

    def transport(self):
        return self.derivative(True).mode()-self.derivative(False)

    def wave(self):
        return self.derivative(True).derivative(True)-self.derivative(False).derivative(False)

    def launch(self):
        return Polynomial(([0, i, 0, 0, p+q, 0, r+s, 0, u+v, 0], (-1)**c*w)
                          for (_, i, _, c, p, q, r, s, u, v), w in self.data.items())

    def zero(self):
        assert not self.data, self.data


def poly(x):
    if isinstance(x, Polynomial):
        return x
    assert isinstance(x, (int, Q))
    return Polynomial([([0]*10, x)])


def monomial(index, exponent=1):
    z = [0]*10
    z[index] = exponent
    return Polynomial([(z, 1)])


def symbolic():
    A, c = monomial(2), monomial(3)
    P = (1-c*c)*Q(1, 2)+(5-6*A)*Q(1, 32)
    w, v, z, h = [poly(0) for _ in range(4)]
    for i, sign in enumerate((1, -1)):
        p = monomial(4+i)
        pair = monomial(5-i)
        mode = monomial(0, sign)
        triple = monomial(0, 3*sign)
        third = -A*p*p*pair.conjugate()*triple*Q(1, 64)
        w += mode*p*Q(1, 2)
        v += mode*p*sign*c*Q(1, 2)
        z += third - mode*(P*p + sign*c*p.derivative(False))*Q(1, 2)
        h += 3*sign*c*third - third.transport()*Q(1, 4)
    # Differentiate the full cubic. The imaginary expansion parameter
    # contributes a minus sign to its conjugated first correction.
    force = Q(17, 16)*w - A*w*w.conjugate()*w
    linear = Q(17, 16)*v - A*(2*v*w*w.conjugate()-w*w*v.conjugate())
    w.transport().zero()
    (w.wave()+2*v.transport()+z.mode().mode()-z-force).zero()
    (v.wave()+2*z.transport()+h.mode().mode()-h-linear).zero()
    launch = monomial(4)
    (w.launch()-launch).zero()
    v.launch().zero()
    z.launch().zero()
    w.mode().launch().zero()
    (w.derivative(True)+v.mode()+w).launch().zero()
    (v.derivative(True)+z.mode()).launch().zero()


def product(*arrays):
    """Multiply majorants written as exponential series through the shortest list."""
    n = min(map(len, arrays))
    p = [1]+[0]*(n-1)
    for arr in arrays:
        p = [sum(p[j-i]*Q(arr[i], factorial(i)) for i in range(j+1))
             for j in range(n)]
    return [factorial(j)*p[j] for j in range(n)]


def constants():
    psi = [Q(3, 20), Q(2, 25), Q(6, 125), Q(4, 125)]
    p = [1]
    for j, u in enumerate(psi, 1):
        assert u == (Q(2, 5)**j+Q(4, 5)**j/4)/4
        p.append(product(psi, p)[-1])
    assert max(p[1:]) < Q(1, 4)
    p = [1]+[Q(1, 4)]*4
    exponent = [Q(1, 2**j) for j in range(5)]
    c = [1, Q(17, 32), Q(3, 16), Q(3, 32)]
    assert all(x/2 + 6*exponent[i]/32 <= 1
               for i, x in enumerate(product(c, c)) if i)
    H = [Q(x, 32) for x in (1, 2, 3, 5, 11)]
    assert all(x/32 <= h for x, h in zip(product(p, p, p, exponent), H))
    rows = [[1, Q(4, 5), Q(7, 4), Q(11, 4)],
            [Q(13, 10), Q(37, 20), 3, 5], [1, 1, 1, 3]]
    for j in range(4):
        assert product(c, p)[j] <= rows[0][j]
        assert product([1]*4, p)[j]+product(c, p[1:])[j]+H[j] <= rows[1][j]
        assert 3*product(c, H)[j]+H[j+1] <= rows[2][j]
    one, two, three = rows
    high = sum(two[:2])+Q(sum(three[:2]), 100)
    assert high <= Q(16, 5) and sum(one[:2])+high/100 <= Q(46, 25)
    force = ((Q(17, 16)+3*Q(5, 4)**2)*Q(16, 5)
             + Q(15, 4)*Q(46, 25)**2 + Q(46, 25)**3/100)
    wave = 2*sum(two[2:])+8*sum(three[1:3])+Q(2*sum(three[2:]), 100)
    assert force+wave < 64
    assert sum(two[1:3])+3*sum(three[:2])+Q(sum(three[1:3]), 100) < 12
    assert 1+Q(1, 100)+Q(2, 10000)+Q(1, 1000000) <= Q(17, 16)
    assert 1+36+5*64 == 357 and 35700*16 < 100**3
    assert Q(9*35701, 4)+Q(404, 100) < 81000
    assert (Q(81000, 400000)+Q(1, 4096)+Q(224, 16000)+Q(1, 256)) < Q(222, 1000)
    assert Q(1242, 1000)*(1-Q(666, 400000000)**2) > Q(124, 100)
    assert 1240000-682**2-222000 > 500000
    assert 1244000-2084**2+222000 < -2800000


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def divide(x, y):
    assert y[0] > 0
    return times(x, (SCALE*SCALE//y[1], -(-SCALE*SCALE//y[0])))


def square(x):
    return times(x, x)


def root():
    a, b = 2*SCALE, 3*SCALE
    while b-a > 1:
        m = (a+b)//2
        if m*m < 5*SCALE*SCALE:
            a = m
        else:
            b = m
    return a, b


def node(cos):
    lo, hi = 0, SCALE//2
    while hi-lo > 16:
        mid = (hi+lo)//2
        q = (mid, mid)
        v = plus(q, times(cos, plus(square(q), frac(-1, 2))))
        if v[0] > 0:
            hi = mid
        elif v[1] < 0:
            lo = mid
        else:
            # Derivative 1+2 cos(gamma) r >= 1 on the entire bracket.
            return max(lo, mid-v[1]), min(hi, mid-v[0])
    return lo, hi


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def attenuation(t):
    term = total = frac(1)
    assert 0 < t[0] <= t[1] < 3*SCALE
    for j in range(1, 76):
        term = times(term, t, frac(1, 2*j))
        total = plus(total, term)
    return divide(frac(1), (total[0], total[1]+term[1]))


def sincos(x):
    z = times(x, frac(1, 32))
    assert max(map(abs, z)) < SCALE//4
    v = minus(square(z))
    s = c = us = uc = frac(1)
    for j in range(1, 19):
        us = times(us, v, frac(1, 2*j*(2*j+1)))
        uc = times(uc, v, frac(1, 2*j*(2*j-1)))
        old_s, old_c = s, c
        s, c = plus(s, us), plus(c, uc)
    s = times(z, (old_s[0], s[1]))
    c = (old_c[0], c[1])
    for _ in range(5):
        s, c = times(frac(2), s, c), plus(square(c), minus(square(s)))
    return s, c


def scaled(x):
    a, b = [u*10**9//SCALE for u in x]
    assert a == b
    return a


def decision(x, cost):
    if x[0] > cost[1]:
        return 1
    if x[1] < -cost[1]:
        return -1
    assert x[0] >= -cost[0] and x[1] <= cost[0]
    return 0


def setup():
    pi = times(frac(4), plus(arc(2), arc(3)))
    root5 = root()
    alpha = times(frac(1, 2), plus(frac(3), minus(root5)))
    angle = times(pi, alpha)
    time = times(frac(5, 2), angle)
    A = attenuation(time)
    assert 222*SCALE < A[0]*1000 <= A[1]*1000 < 224*SCALE
    c = plus(frac(-1), times(frac(17, 32), time),
             times(frac(3, 4), plus(A, frac(-1))))
    assert 0 < c[0] <= c[1] < SCALE//64
    P = plus(frac(21, 32), times(frac(-1, 2), square(c)), times(frac(-3, 16), A))
    B = plus(frac(21, 16), times(frac(-5, 16), A))
    assert 1242*SCALE < B[0]*1000 <= B[1]*1000 < 1244*SCALE
    f = divide(times(pi, frac(2, 5)), root5)
    sin, cos = sincos(angle)
    assert 0 < cos[0] and sin[0] > 0
    r = node(cos)
    assert 0 < r[0] <= r[1] < SCALE//2
    # Add the two slopes before using the node relation.
    double_r = plus(times(frac(2), square(r)), frac(-1))
    cos2 = sincos(times(frac(2), angle))[1]
    slope = times(frac(1, 10), plus(times(frac(2), r, cos), times(double_r, cos2)))
    assert slope[0] > 0

    def field(n, turns, shift, slopes):
        k = frac(2*n, 5)
        z = plus(times(pi, plus(times(frac(n), alpha), frac(-turns))), shift)
        s, w = sincos(z)
        third = sincos(times(frac(3), z))[1]
        # After removal of the common phase the leading term is real.
        # Only the real part of order two contributes to this power.
        first = times(c, s)
        second = plus(times(P, w), times(A, third, frac(1, 32)),
                      times(frac(-1, 2), slopes, c, s))
        return plus(times(square(k), plus(square(w), frac(-1))),
                    times(frac(2), k, w, first),
                    square(first), times(frac(2), w, second))

    return field, sin, cos, slope, f, c


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    symbolic()
    constants()
    tests = table("tests.csv", "b j m n node peak opposite mean s0 s1 s2 s3", 66)
    controls = table("controls.csv", "j n slope node double change s0 s1 s2", 9)
    field, sin, cos, slope, f, c = setup()
    fib = [0, 1]
    while len(fib) <= 50:
        fib.append(sum(fib[-2:]))
    misses = []
    unresolved = 0
    for b in (2, 6, 10):
        ripple = frac(1, 2**b)
        for j in range(31, 42):
            for m in (1, 2):
                n, turns = m*fib[j], m*fib[j-2]
                assert n >= 10**6
                scale = times(frac(2*n, 5), ripple, sin)
                offset = divide(plus(times(frac((-1)**j*m**2), f), minus(c)), scale)
                angular = minus(sincos(offset)[0])
                centers = []
                for loc in (frac(0), angular, minus(angular)):
                    shift = times(ripple, sin, loc)
                    slopes = times(frac(4, 5), ripple, loc, cos)
                    centers.append(field(n, turns, shift, slopes))
                centers.append(times(frac(1, 2), plus(*centers[1:])))
                calls = [decision(x, frac(202500, n)) for x in centers]
                row = (b, j, m, n, *map(scaled, centers), *calls)
                assert next(tests) == row
                if details and b == 2:
                    print("457 sine", *row)
                unresolved += calls.count(0)
                good = [1, 1, (-1)**j, 1] if m == 1 else [-1, 1, -1, -1]
                if m == 1 and j in (31, 32, 34):
                    good[2] = 0
                if calls != good:
                    misses.append((b, j, m, calls))
    for j in range(42, 51):
        n, turns = fib[j], fib[j-2]
        centers = [field(m*n, m*turns, frac(0), slope) for m in (1, 2)]
        change = plus(field(n+1, turns, frac(0), slope),
                      minus(field(n+1, turns, frac(0), frac(0))))
        centers.append(change)
        costs = [frac(202500, n), frac(202500, 2*n), frac(405000, n+1)]
        calls = [decision(x, w) for x, w in zip(centers, costs)]
        row = (j, n, scaled(slope), *map(scaled, centers), *calls)
        assert next(controls) == row
        if details:
            print("457 skew", *row)
        unresolved += calls.count(0)
        if calls != [1, -1, 0 if j < 46 else -1]:
            misses.append(("skew", j, calls))
    print("457 verified algebra, 66 sine rows and 9 skew rows.")
    print("457 bounds straddling zero", unresolved, "forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
