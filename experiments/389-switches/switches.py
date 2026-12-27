"""Certify the four period derivatives, the sign polynomial and the ring counts."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


class Poly(dict):
    """Sparse rational polynomials with sorted strings as monomials."""

    @staticmethod
    def of(x):
        if isinstance(x, Poly):
            return x
        return Poly({"": F(x)}) if x else Poly()

    def __add__(self, rhs):
        out = Poly(self)
        for k, v in self.of(rhs).items():
            out[k] = out.get(k, 0)+v
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, rhs):
        return self+(-self.of(rhs))

    def __rsub__(self, lhs):
        return -self+lhs

    def __mul__(self, rhs):
        out = Poly()
        for a, v in self.items():
            for b, w in self.of(rhs).items():
                k = "".join(sorted(a+b))
                out[k] = out.get(k, 0)+v*w
                if not out[k]:
                    del out[k]
        return out

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        ans = Poly.of(1)
        for _ in range(n):
            ans *= self
        return ans

    def dx(self, letter):
        return Poly({k.replace(letter, "", 1): v*k.count(letter)
                     for k, v in self.items() if letter in k})

    def coeff(self, letter, n):
        return Poly({k.replace(letter, ""): v for k, v in self.items() if k.count(letter) == n})

    def degree(self, letter):
        return max((k.count(letter) for k in self), default=-1)

    def divide(self, denominator):
        # Leading monomial in total degree then lexicographic order.
        def lead(p):
            return max(p, key=lambda k: (len(k), k))

        d = self.of(denominator)
        divisor = lead(d)
        result, left = Poly(), self
        while left:
            key = lead(left)
            remaining = key
            for ch in divisor:
                assert ch in remaining
                remaining = remaining.replace(ch, "", 1)
            part = Poly({remaining: left[key]/d[divisor]})
            result += part
            left -= part*d
        assert self == result*d
        return result


def letters(names):
    return (Poly({ch: F(1)}) for ch in names)


def verify_row(x, p, factor, num, den, direction, mult, y):
    d = den.degree("x")
    assert d in (1, 3)
    lhs = mult*(2*factor*(num.dx(direction)*den-num*den.dx(direction))*p
                -factor*num*den*p.dx(direction)+factor.dx(direction)*num*den*p)
    remainder = lhs-2*y*den**2*p
    assert remainder.degree("x") <= 2*d+4
    assert max(remainder.degree("b"), remainder.degree("u")) <= 10

    def column(q):
        return 2*q.dx("x")*den*p-2*q*den.dx("x")*p-q*den*p.dx("x")

    q = Poly()
    for k in range(d+2, -1, -1):
        index = k+d+2
        divisor = (-2)*(2*k-2*d-3)*den.coeff("x", d)
        power = x**k
        assert divisor == column(power).coeff("x", index)
        piece = remainder.coeff("x", index).divide(divisor)*power
        q += piece
        remainder -= column(piece)
        assert remainder.degree("x") < index
    assert not remainder and lhs == 2*y*den**2*p+column(q)


def derivatives():
    x, b, u = letters("xbu")
    d, B = 1-u, 1+b
    p = -2*x**3+(u-2*b)*x*x+u*B*x+u*b
    w = -2*d*x*x+2*B*u*x+B*u
    s = (2+u)*B-2*d
    f = s*(2*x**3+(2*b+3*u)*x*x+3*B*u*x)+3*B**2*u**2
    delta = 3*s*u*(3*u*(B+2)-2*b*b)
    h, k = u*(1-b)-2*b*b, 8+u
    pb = d*(b+x)
    pu = u*((5+u)*b*b+3*b-2-u)+(-(4+2*u)*b*b+(u-4)*b+3*u)*x
    jb = u*((2+u)*b*b+4*u*b+u)+u*((4+u)*b+5*u)*x
    ju = (-(8+8*u+u*u)*b**3-(24*u+4*u*u)*b*b-(4*u+u*u)*b+6*u*u
          +(-4*b**3-(16+6*u+u*u)*b*b-(14*u+2*u*u)*b+3*u*u)*x)
    verify_row(x, p, B*d, Poly.of(1), 1-x, "b", h, pb)
    verify_row(x, p, B*d, Poly.of(1), 1-x, "u", u*k*h, pu)
    verify_row(x, p, delta, w, f, "b", h, 6*jb)
    verify_row(x, p, delta, w, f, "u", k*h, 6*ju)
    v = (jb*pu-u*ju*pb).divide(u*h)
    for key in v:
        assert key.count("x") <= 2 and len(key.replace("u", "")) <= 3 and key.count("u") <= 2
    return v


def gradients():
    v = derivatives()
    q, t, z = letters("qtz")
    dist = t*q*(2+q)
    numerators = {"b": dist-q*(1+q), "x": q*(1+q)-dist*z, "u": 2*q*q}
    middle = Poly()
    for key, coefficient in v.items():
        term = coefficient*(1+q)**(5-len(key))
        for ch in key:
            term *= numerators[ch]
        middle += term
    assert all(middle.degree(key) <= deg for key, deg in zip("qtz", (10, 3, 2), strict=True))
    r, s, w = letters("rsw")
    cleared = Poly()
    for key, c in middle.items():
        i, j, k = (key.count(ch) for ch in "qtz")
        cleared += (c*r**i*(1+r)**(10-i)*s**j*(1+s)**(3-j)
                    *(1+2*w)**k*(2+2*w)**(2-k))
    assert all(cleared.degree(key) <= deg for key, deg in zip("rsw", (10, 3, 2), strict=True))
    rows = []
    for i in range(11):
        for j in range(4):
            for k in range(3):
                c = cleared.get("r"*i+"s"*j+"w"*k, F(0))
                assert c.denominator == 1 and c <= 0
                rows.append((i, j, k, int(c)))
    assert sum(c < 0 for *_, c in rows) == 69 and len(rows) == 132
    return rows


def sequences():
    m, j = 1, 0
    n, k = 1, 1
    for _ in range(16):
        m, j = 7*m+24*j, 2*m+7*j
        k, n = 7*k+6*n, 8*k+7*n
        assert m*m-12*j*j == 1 and 4*k*k-3*n*n == 1
        for cells, last, delta in ((m, 3*j, 3), (n, k-1, 8*k-5)):
            assert 3*cells**2-4*last**2 == delta
            assert 2*last > cells and 4*last**2 < 3*cells**2 < 4*(last+1)**2


def thresholds():
    sequences()
    rows = []
    for m in range(1, 129):
        start = m//2+1
        indices = [(i, F(i*i, m*m)-F(1, 4)) for i in range(start, m)]

        def wins(n):
            sigma2 = F(4*n*n, m*m)
            return [i for i, v in indices if sigma2*(1-2*v) > 1-v*v]

        counts = tuple(len(wins(n)) for n in (start, m, 2*m, 8*m))
        possible = [(i, v) for i, v in indices if 2*v < 1]
        assert (counts[0] == 0) == (m in (1, 2, 4))
        assert (counts[1] == 0) == (m <= 2)
        assert list(counts) == sorted(counts) and counts[-1] <= len(possible)
        if possible:
            last, v = possible[-1]
            delta = 3*m*m-4*last*last
            assert 4*last**2 < 3*m*m < 4*(last+1)**2 and delta >= 3
            cut = m*m*(1-v*v)/(4*(1-2*v))
            least = isqrt(cut.numerator//cut.denominator)+1
            assert least >= start and len(wins(least)) == len(possible)
            if least > start:
                assert len(wins(least-1)) < len(possible)
        else:
            assert m <= 2
            last = delta = 0
            least = start
        rows.append((m, start, *counts, len(possible), last, delta, least))
    return rows


def score(rows):
    assert len(rows) == 128
    misses = []
    costs = [F(row[-1], row[0]) for row in rows]
    if [i for i, c in enumerate(costs, 1) if c == max(costs)] != [97]:
        misses.append("largest cost per cell")
    if not 34 < costs[96] < 35:
        misses.append("97 cells")
    short = [row[0] for row in rows if row[5] < row[6]]
    if not short or min(short) <= 6:
        misses.append(("eight turns per cell", short))
    return misses


def save(name, header, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    polynomial = gradients()
    rows = thresholds()
    misses = score(rows)
    save("gradients.csv", "r s w coefficient", polynomial)
    save("thresholds.csv", "m n0 at_n0 at_m at_2m at_8m possible last delta least_n", rows)
    print("389 signed coefficients", sum(bool(row[-1]) for row in polynomial))
    print("97 cells", rows[96])
    print("misses", misses)


if __name__ == "__main__":
    main()
