"""Recover launch dot products by triangular Fourier equations."""

import csv
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if (ROOT/"source607.py").exists():
    import source607 as poly
else:
    sys.path.insert(0, str(ROOT.parent/"607-pattern"))
    import pattern as poly


def algebra(s, lam):
    @lru_cache(None)
    def power(n):
        return poly.mul(power(n-1), s) if n else poly.ONE

    class F:
        """p / (den * S^d). Keep S powers even when values vanish."""

        def __init__(self, p, d=0, den=1):
            self.p, self.d, self.den = p, d, den

        def lift(self, d):
            return poly.mul(self.p, power(d-self.d))

        def __add__(self, other):
            d, den = max(self.d, other.d), lcm(self.den, other.den)
            terms = [poly.times(den//u.den, u.lift(d)) for u in (self, other)]
            return F(poly.add(*terms), d, den)

        def __sub__(self, other):
            return self+(-1)*other

        def __mul__(self, other):
            if type(other) is int:
                return F(poly.times(other, self.p), self.d, self.den)
            return F(poly.mul(self.p, other.p), self.d+other.d, self.den*other.den)

        __rmul__ = __mul__

        def over(self, den, d=0):
            return F(self.p, self.d+d, self.den*den)

        def dx(self):
            q = poly.derivative(self.p, lam)
            if not self.d:
                return F(q, 0, self.den)
            r = poly.times(-self.d, poly.mul(self.p, poly.derivative(s, lam)))
            return F(poly.add(poly.mul(q, s), r), self.d+1, self.den)

        def xx(self):
            return self.dx().dx()

        def grid(self, sites):
            return F(poly.fold(self.p, sites), self.d, self.den)

        def read(self, sites, k, design):
            # Recover an integer trigonometric polynomial within the grid band.
            inv, divisor = poly.inverse(k, sites)
            p = poly.fold(self.p, sites)
            for _ in range((2-design)*self.d):
                p = poly.divide(poly.fold(poly.mul(inv, p), sites), divisor)
            result = poly.divide(p, self.den)
            assert (self-F(result)).grid(sites).p == {}
            return result

    return F


def jet(u, v, r):
    return sum((comb(r, j)*u[j]*v[r-j] for j in range(1, r+1)), u[0]*v[r])


def known(u, i, delta, r):
    # U_tt - U_xx = 2(1-U-2I)U + Delta, 2U Delta = U_t²-U_x².
    # Given U through r+1, separate off the only unknown term -4 S I_r.
    space = [x.dx() for x in u[:r+1]]
    numerator = jet(u[1:], u[1:], r)-jet(space, space, r)
    forced = u[r].xx()+2*u[r]-2*jet(u, u, r)
    for j in range(1, r+1):
        w = comb(r, j)*u[j]
        numerator = numerator-2*w*delta[r-j]
        forced = forced-4*w*i[r-j]
    delta.append(numerator.over(2, 1))
    return forced+delta[-1]


def launch(s, v, p, F, depth=7, formal=False):
    u = [F(s), F({})]
    fields = [[v, p], [{-j: c for j, c in v.items()},
                       {-j: (-c if formal else c) for j, c in p.items()}]]
    fields = [[F(c, 0, 8 if formal else 1) for c in row] for row in fields]
    i, f, delta = [], [], []
    for r in range(depth-1):
        base = known(u, i, delta, r)
        i.append(jet(*fields, r))
        u.append(base-4*u[0]*i[-1])
        f.append(F({} if r else poly.ONE)-2*u[r]-16*i[r])
        for field in fields:
            field.append(field[r].xx()+jet(f, field, r))
    return u


def offset(i, f, r):
    # Compact observation at r >= 2 equals I_r/2 plus this offset.
    d = (-1)*i[r-2].xx().over(2)-jet(f, i, r-2)
    if r == 2:
        return d
    if r == 3:
        return d-f[0]*i[1]
    h = i[0].xx()+i[2]
    if r == 4:
        return d-f[0]*h+f[0].dx()*i[0].dx()-f[1]*i[1]
    return (d-f[1]*h-f[0]*(i[1].xx()+i[3])+f[1].dx()*i[0].dx()
            +3*f[0].dx()*i[1].dx()-f[2]*i[1]-f[1]*i[2]-f[0].xx()*i[1])


def triangular(f, rhs, n, lam, current):
    degree = max(f)
    assert degree > n and f[degree] == f[-degree] == -2
    data = {}
    for sign in (1, -1):
        for j in range(n, -1, -1):
            mode = sign*(degree+j)
            residual = rhs.get(mode, 0)
            for k in range(n, j-1, -1):
                m = sign*k
                scale = 4*lam*(mode-2*m) if current else -4
                factor = scale*f.get(mode-m, 0)
                if j != k:
                    residual -= factor*data[m]
            assert residual % factor == 0
            value = residual//factor
            if m in data:
                assert data[m] == value
            data[m] = value
    return {j: x for j, x in data.items() if x}


def recover(samples, s, F, design, k, n, lam):
    sites = 2*(max(s)+n)+1

    def read(y):
        return y.read(sites, k, design)

    u = [F(s), F({})]
    delta, i, f, short = [], [], [], []
    for r, sample in enumerate(samples):
        base = known(u, i, delta, r)
        value = (base-sample).over(4, 1)
        if r < 2:
            compact = F(read(value))
            i.append(compact)
        else:
            bias = offset(i, f, r)
            compact = F(read(value.over(2)+bias))
            i.append(2*(compact-bias))
        short.append(compact)
        u.append(base-4*u[0]*i[r])
        assert (u[-1]-sample).grid(sites).p == {}
        f.append(F({} if r else poly.ONE)-2*u[r]-16*i[r])
    x = triangular(f[0].p, short[4].p, n, lam, False)
    y = read(short[2]+F(x))
    l = short[5]-f[0]*(i[1].xx()+4*short[3])+4*F(x)*f[1]
    j2 = triangular(f[0].p, read(l), n, lam, True)
    extra = {} if i[0].p else read((2*i[2].xx()-i[4]+8*f[0]*F(y)).over(8))
    return x, y, j2, extra


def profile(k, design):
    p = {-k: 1, 0: 3, k: 1}
    return p if design else poly.mul(p, p)


def tests():
    for b, c, lam, design in product(range(1, 4), range(4), range(1, 9), (0, 1)):
        k = (1+design)*b+1
        s = profile(k, design)
        sites = 2*(max(s)+2*b)+1
        modes = range(-b, b+1)
        v = {j: (j*j+3*j+2*c) % 7-3 for j in modes} if c else {}
        p = {j: (2*j*j-j+3*c) % 5-2 for j in modes} if c != 1 else {}
        F = algebra(s, lam)
        samples = [z.grid(sites) for z in launch(s, v, p, F)[2:]]
        grams = recover(samples, s, F, design, k, 2*b, lam)
        w = {-j: y for j, y in v.items()}
        q = {-j: y for j, y in p.items()}
        dx = poly.derivative
        x = poly.mul(dx(v, lam), dx(w, lam))
        y = poly.mul(p, q)
        j2 = poly.add(poly.mul(dx(v, lam), q), poly.mul(dx(w, lam), p))
        extra = {} if c else poly.mul(dx(p, lam), dx(q, lam))
        assert grams == (x, y, j2, extra)
        yield b, c, lam, design, sites, *(sum(t*t for t in g.values()) for g in grams)


def quotient(value, s):
    # Highest Laurent exponents subtract under division. Check exactness.
    p = value.p
    for _ in range(value.d):
        start = min(p)-min(s)
        out = {}
        while p:
            j = max(p)-max(s)
            assert j >= start and s[max(s)] == 1
            out[j] = p[max(p)]
            p = poly.add(p, poly.mul({j: -out[j]}, s))
        p = out
    return {k: Fraction(v, value.den) for k, v in p.items()}


def controls():
    for b, lam, design in product(range(1, 4), range(1, 11), (0, 1)):
        s = profile((1+design)*b, design)
        F = algebra(s, lam)
        v = {b: 8, -b: -1}
        plus, minus = [launch(s, v, poly.times(w, v), F, 9, True) for w in (1, -1)]
        first = mode = 0
        top = Fraction(0)
        for j, (p, m) in enumerate(zip(plus, minus, strict=True)):
            if (p-m).p:
                first = j
                try:
                    values = quotient(F(s)*(p-m), s)
                    mode = max(values)
                    top = values[mode]
                except AssertionError:
                    print("non-Laurent difference", b, lam, design)
                break
        yield b, lam, design, first, mode, top.numerator, top.denominator


def gain():
    for b in range(1, 11):
        n = 2*b
        f = {0: -37, n: -16, -n: -16, n+1: -2, -n-1: -2}
        # Divide the physical equations by i. Scale to integral coefficients.
        factor = 16*lcm(*(h*(h+1) for h in range(1, n+1)))
        through = triangular(f, {2*n: factor, -2*n: -factor}, n, 1, True)
        measured = Fraction(abs(through[0]), 160*factor)
        assert measured == Fraction(8**(n-1), 1280*n*(n+1))
        print("B, gain times 2pi/96", b, measured, float(measured))


def save(name, header, rows):
    data = list(rows)
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    gain()
    save("tests.csv", "B c lambda design sites X Y J2 extra", tests())
    save("controls.csv", "B lambda design first mode num den", controls())
