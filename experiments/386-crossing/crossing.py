"""Verify the critical shape identity and enclose its values for whole turns."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12


class Poly(dict):
    """Polynomial with one letter per variable and sorted monomial names."""

    @staticmethod
    def of(x):
        if isinstance(x, Poly):
            return x
        return Poly({"": Q(x)}) if x else Poly()

    def __add__(self, other):
        result = Poly(self)
        for name, x in self.of(other).items():
            result[name] = result.get(name, 0)+x
            if not result[name]:
                del result[name]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, v):
        return self+(-self.of(v))

    def __rsub__(self, v):
        return -self+v

    def __mul__(self, v):
        result = Poly()
        for a, x in self.items():
            for b, y in self.of(v).items():
                result += Poly({"".join(sorted(a+b)): x*y})
        return result

    __rmul__ = __mul__

    def dx(self):
        return Poly({k.replace("x", "", 1): v*k.count("x")
                     for k, v in self.items() if "x" in k})


def identities():
    x, b, u, q = [Poly({key: Q(1)}) for key in "xbuq"]
    big_b, d, rho = 1+b, 1-u, 1-x
    p = -2*x*x*x+(u-2*b)*x*x+u*big_b*x+u*b
    assert p == -2*(x+b)*(x*x-Q(1, 2)*u*(x+1))
    w = -2*d*x*x+2*big_b*u*x+big_b*u
    n = big_b*(2-Q(1, 2)*u)-big_b*big_b-d
    assert w == 2*n+2*(big_b-rho)*(d*rho-2*d+big_b)

    def second(v):
        return v.dx().dx()*p+Q(1, 2)*v.dx()*p.dx()

    s = (2+u)*big_b-2*d
    j = s*(2*x*x-u*(2-big_b))
    assert j == second(w)-(6*rho-2*big_b-4*d)*w-8*d*(x+b)*x*x
    f = s*(2*x*x*x+(2*b+3*u)*x*x+3*big_b*u*x)+3*big_b*big_b*u*u
    delta = 3*s*u*(3*u*(big_b+2)-2*b*b)
    left = (w*f.dx()*f.dx()*p-2*w*f*second(f)
            +2*w.dx()*f*f.dx()*p-4*j*f*f)
    assert left == delta*w*w*w
    assert max(key.count("x") for key in left) <= 9
    assert f == 2*s*x*x*(x+b)+3*s*u*x*(x+big_b)+3*big_b*big_b*u*u

    # Clear 1+q in u, D and S, then compare the root and shape formulas.
    l, r = 1+q, 1+q+q*q
    ac = (1-q)*(1+2*q)
    assert l-2*q*q == ac and 2*l+2*q*q == 2*r
    assert 2*big_b*big_b*q*q-(2*r*big_b-2*ac)*b == 2*(q-l*b)*(q+b)
    num, den = (1-q)*(1-q)*l, r*(2+q)
    assert (ac-r*(1-q))*l == q*num
    assert num*q*(2+q)*r == den*q*(1-q)*(1-q*q)
    assert (num["q"]*den[""]-den["q"]*num[""])/den[""]**2 == -Q(5, 4)


@lru_cache(None)
def moments(k):
    # c_j = binomial(2j,j)/2^(2j).
    values = [1]
    for j in range(1, k):
        values.append(values[-1]*(4*j-2)//j)
    return values


def average(t, r, bits):
    assert 0 <= t <= Q(1, 2) and 0 <= r <= Q(1, 4)
    k = bits+16
    unit = 1 << bits
    low = high = f0 = f1 = v0 = v1 = unit
    for j, num in enumerate(moments(k)[1:], 1):
        # v_j = c_j t^j, then f_j = v_j - r f_(j-1).
        m, n = (2*j-1)*t.numerator, 2*j*t.denominator
        v0, v1 = v0*m//n, (v1*m+n-1)//n
        m, n = r.numerator, r.denominator
        f0, f1 = v0-(f1*m+n-1)//n, v1-f0*m//n
        low += (f0*num) >> (2*j)
        high -= (-f1*num) >> (2*j)
    error = Q(2*(k+2), 1 << k)
    result = Q(low, unit)-error, Q(high, unit)+error
    assert 0 < result[0] <= result[1] and result[1]-result[0] < Q(1, 2**128)
    return result


def shape(q):
    d = (1-q*q)/(q*(2+q))
    t = (1-q)**2*(1+q)/((1+q+q*q)*(2+q))
    r = q*(1-q)/(1+q+q*q)
    assert t == r*d and 0 < t < Q(1, 2)
    return d, t, r


def compare(q, n, bits):
    d, t, r = shape(q)
    a = (d+1)*(1+r)
    lo, hi = average(t, r, bits)
    if a*lo**2 > 4*n*n:
        return 1
    if a*hi**2 < 4*n*n:
        return -1
    raise ArithmeticError("phase")


def radical(low, high, bits):
    scale = 2**bits
    a, b = low*scale**2, high*scale**2
    x, y = isqrt(floor(a)), isqrt(floor(b))
    return Q(x, scale), Q(y+int(y*y < b), scale)


def pack(*pairs):
    row = []
    for low, high in pairs:
        assert 0 < low <= high
        a, b = low*UNIT, high*UNIT
        if floor(a) != floor(b) or ceil(a) != ceil(b):
            raise ArithmeticError("grid rounding")
        row.extend((floor(a), ceil(b)))
    return tuple(row)


def level(n, bits):
    left, right = Q(0), Q(1)
    count = 4*n*n
    for step in range(bits-16):
        q = (left+right)/2
        if compare(q, n, bits) > 0:
            left = q
        else:
            right = q
        if step < 63 or step % 8 != 7 or left == 0 or right == 1:
            continue
        d0, t0, _ = shape(right)
        d1, t1, _ = shape(left)
        k0 = average(t0, Q(0), bits)[0]
        k1 = average(t1, Q(0), bits)[1]
        x, y = radical(3*d0+t0+1, 3*d1+t1+1, bits)
        try:
            return (n, *pack((left, right), (t0, t1), (count*left, count*right),
                             (count*(Q(1, 2)-t1), count*(Q(1, 2)-t0)),
                             (x*k0/(2*n), y*k1/(2*n))))
        except ArithmeticError:
            continue
    raise ArithmeticError("unresolved shape")


def limits(bits):
    a, b = average(Q(1, 2), Q(0), bits)
    return pack((a, b), (a*a/2, b*b/2), (5*a*a/8, 5*b*b/8),
                radical(Q(3), Q(3), bits))


def score(roots, rows):
    misses = []
    assert len(roots) == 8 and len(rows) == 16
    if not 696*UNIT < 1000*roots[2] <= 1000*roots[3] < 697*UNIT:
        misses.append("scaled q limit")
    one = rows[0]
    if not (6*one[1] > UNIT and 5*one[2] < UNIT):
        misses.append("one-turn q")
    if not (100*one[3] > 28*UNIT and 100*one[4] < 32*UNIT):
        misses.append("one-turn t")
    if not (100*one[9] > 158*UNIT and 100*one[10] < 160*UNIT):
        misses.append("one-turn period")
    for i, row in enumerate(rows):
        assert row[0] == i+1 and len(row) == 11
        assert 0 < row[1] <= row[2] < UNIT and 0 < row[3] <= row[4] < UNIT//2
        if i:
            assert row[2] < rows[i-1][1] and row[3] > rows[i-1][4]
        for pos in (5, 7, 9):
            lo, hi = row[pos:pos+2]
            base, top = roots[pos-3:pos-1]
            if pos == 5:
                good = lo > top and (not i or hi < rows[i-1][pos])
            else:
                good = hi < base and (not i or lo > rows[i-1][pos+1])
            if not good:
                misses.append(("approach", i+1, pos))
            if i == 15 and max(hi-base, top-lo) >= UNIT//1000:
                misses.append(("distance", pos))
    return misses


def save(name, fields, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    for bits in (160, 224, 320, 512):
        try:
            roots = limits(bits)
            rows = [level(n, bits) for n in range(1, 17)]
        except ArithmeticError:
            continue
        break
    else:
        raise ArithmeticError("Unresolved critical comparison")
    misses = score(roots, rows)
    labels = ("scaled_q", "scaled_t", "length")
    suffixes = ("_lo12", "_hi12")
    header = " ".join(key+side for key in ("k", *labels) for side in suffixes)
    save("roots.csv", header, [roots])
    header = " ".join(key+side for key in ("q", "t", *labels) for side in suffixes)
    save("levels.csv", "n "+header, rows)
    print("386 limits", roots)
    print("one and sixteen turns", rows[0], rows[-1])
    print("misses", misses)


if __name__ == "__main__":
    main()
