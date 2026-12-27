"""367. Photon budgets from a half-light radius and two bright rings."""
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


class Refine(Exception):
    """A comparison or rounding is still undecided."""


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __add__(self, other):
        if isinstance(other, Interval):
            return Interval(self.lo+other.lo, self.hi+other.hi)
        return Interval(self.lo+other, self.hi+other)

    def scale(self, factor):
        a, b = self.lo*factor, self.hi*factor
        return Interval(min(a, b), max(a, b))

    def __lt__(self, other):
        if self.hi < other.lo:
            return True
        if self.lo > other.hi:
            return False
        raise Refine("strict comparison")

    def rounded(self, operation=floor):
        if operation(self.lo) != operation(self.hi):
            raise Refine("integer field")
        return operation(self.lo)

    def billionths(self):
        return self.scale(10**9).rounded()


def small_log(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    a, b = z.numerator, z.denominator
    u, v = a, b
    low = high = 0
    # Each odd term is rounded separately. The remaining terms
    # are bounded by a geometric series of ratio z².
    count = BITS//3+2
    for j in range(count):
        den = v*(2*j+1)
        low += 2*S*u//den
        high -= (-2*S*u)//den
        u *= a*a
        v *= b*b
    high -= (-2*S*u*b*b)//(v*(2*count+1)*(b*b-a*a))
    return Interval(F(low, S), F(high, S))


def log(x):
    x = F(x)
    assert x > 0
    j = x.numerator.bit_length()-x.denominator.bit_length()
    if x < F(2)**j:
        j -= 1
    return small_log(x/F(2)**j)+LOG2.scale(j)


def log_interval(x):
    return Interval(log(x.lo).lo, log(x.hi).hi)


def exponent(value, operation):
    assert value.lo > 0
    quotient = Interval(value.lo/LOG2.hi, value.hi/LOG2.lo)
    k = quotient.rounded(operation)
    left = k-1 if operation is ceil else k
    assert LOG2.scale(left) < value < LOG2.scale(left+1)
    return k


def margins():
    # Geometric bound on the remainder starting at 1/5!.
    partial = sum(F(1, factorial(i)) for i in range(5))
    assert F(8, 3) < partial < partial+F(1, factorial(5))*F(6, 5) < 3
    # Bounds on y^j exp(1-y), and on B and its first two derivatives.
    top = [0]+[j**j*F(3, 8)**(j-1) for j in range(1, 5)]
    assert 1-top[2] >= -1 and top[4]+2*top[3] <= 22
    assert F(1, 2) > F(1, 3)
    for m in (3, 4):
        n = 2*m+2
        assert 1 <= F(n, 8)
        assert F(7, 2*n)*F(3, 4) <= F(21, 64)
        assert F(64, 43)*F(11, 9) < 2
        assert F(2, 1)/F(1, 10)**2 == 200
        h = F(m, 2)
        dp = h*3
        ddp = h*(h+1)*9+h*3*22
        assert dp <= 6 and ddp <= 186
        assert m+2*dp <= 16 and 4*((m+1)*dp+ddp) <= 864
        # Interior, then the lower and upper bounds outside, in units of b^-2.
        assert 3+32 == 35 and 1+864+16 <= 882
        assert 35*127+882 < F(127**2, 2)
        assert 3*127+17 < 127**2 and 2*127+F(3, 4) < 127**2
        assert 1-F(9, 16)+F(16, 64) < 2
        # For the fixed band of 364 use r>=8, r<=16<=L, |z|<=1.
        assert F(8**2, 8**2+8**2)**m * F(1, 2)**4 / 8**2 >= F(1, 128)**2


def tables(misses):
    margins()
    upper, rings = [], []
    previous = None
    first_u = first_v = None
    for j in range(10, 25):
        x = 1 << j
        # Kt=1 and KT=1+X/2 in the heat comparison.
        t, T = 1, 1+F(x, 2)
        assert t+T+x*x/(4*(T-t)) == 2+x
        factor = 2*(2*x)**10*T**11
        minus_log_P = log(factor)+(2*x+4)
        U = log(20000*factor)+(2*x+4)
        c = exponent(U, ceil)
        u = LOG2.scale(F(c, x))

        square = (x*x-2)*S*S
        z = isqrt(square)
        assert z*z < square < (z+1)**2
        Z = Interval(F(z, S), F(z+1, S))
        beta = Z.scale(F(128, x))
        assert 127 < beta.lo <= beta.hi < 128
        length = Z+beta.scale(-2)+(-2)
        assert length.lo > 5*beta.hi
        # Log bounds on the band and on the unnormalized core and tail.
        band = beta.scale(-2)+(-2)
        tail = (Z+length.scale(-1)).scale(-2)+LOG2.scale(-1)
        assert tail < band+LOG2.scale(-1)
        core = log_interval(beta)+(length+beta.scale(-2)).scale(-2)
        base = Z.scale(2)+beta.scale(-10)+(-6)
        minus_log_p = base+log_interval(beta).scale(-1)
        direct = band+core.scale(-1)
        assert direct.lo <= minus_log_p.lo <= minus_log_p.hi <= direct.hi
        assert minus_log_p.lo > 0
        V = base+log_interval(beta.scale(F(50, 49))).scale(-1)
        f = exponent(V, floor)
        v = LOG2.scale(F(f, x))
        assert 0 < v.lo <= v.hi < 2 < u.lo
        upper.append([j, x, minus_log_P.billionths(), U.billionths(), c, u.billionths()])
        rings.append([j, x, Z.billionths(), minus_log_p.billionths(),
                      V.billionths(), f, v.billionths(), c-f])

        if previous:
            last_u, last_v, gap = previous
            if not u < last_u:
                misses.append(("u decrease", j))
            if not last_v < v:
                misses.append(("v increase", j))
            if c-f-gap not in (20, 21, 22):
                misses.append(("gap increment", j, c-f-gap))
        previous = u, v, c-f
        if first_u is None and u < Interval(F(201, 100), F(201, 100)):
            first_u = j
        if first_v is None and Interval(F(199, 100), F(199, 100)) < v:
            first_v = j
    if first_u != 15:
        misses.append(("first u below 2.01", first_u))
    if first_v != 17:
        misses.append(("first v above 1.99", first_v))
    return upper, rings


def main():
    global BITS, S, LOG2
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for BITS in (192, 384, 768):
        S = 1 << BITS
        LOG2 = small_log(F(2))
        misses = []
        try:
            upper, rings = tables(misses)
            break
        except Refine as why:
            print("unresolved at", BITS, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons. Tables unchanged.")
    assert len(upper) == len(rings) == 15
    for name, fields, rows in (
        ("upper.csv", "j X minus_log_P U0 c u", upper),
        ("rings.csv", "j X Z minus_log_p V0 f v gap", rings),
    ):
        with (HERE / name).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
    print("367 wrote 15 upper and 15 ring bounds at", BITS, "bits")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
