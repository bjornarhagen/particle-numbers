"""384. Exact controls and interval bounds for a miscentered rotation."""
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
RECIPROCALS = (4, 100, 2**128)
LIMITS = (1, 4, 2**32)


class Poly(dict):
    """Sorted letters encode each monomial."""
    def __add__(self, other):
        p = Poly(self)
        for key, value in polynomial(other).items():
            p[key] = p.get(key, 0)+value
            if p[key] == 0:
                del p[key]
        return p

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        p = Poly()
        for key, value in self.items():
            for k, v in polynomial(other).items():
                p = p+Poly({"".join(sorted(key+k)): value*v})
        return p

    __rmul__ = __mul__

    def derivative(self, letter):
        return Poly({key.replace(letter, "", 1): key.count(letter)*value
                     for key, value in self.items() if letter in key})


def polynomial(x):
    return x if isinstance(x, Poly) else Poly({"": x})


def identities():
    l, r, z, a, x, A = [Poly({letter: 1}) for letter in "lrzaxA"]
    # r is squared radius. Cancel the common power of a²+r.
    size = 2*l+3
    t = size*size+r
    first = -F(1, 2)*size
    second = first*(first-1)
    assert 4*((l+1)*t*first+r*second) == size*(3*r-(size-1)*size*size)
    v = a*a+z*z
    assert -2*v+8*z*z == 6*z*z-2*a*a
    # Upper and lower signed coefficient margins for r/a² and z²/a².
    for sign in (1, -1):
        margin = (size-1)*(1+x)*(1+x)+sign*(3*x-(size-1))
        assert min(margin.values()) > 0
    assert 2*(1+x)*(1+x)+(6*x-2) == 2*x*x+10*x
    assert 2*(1+x)*(1+x)-(6*x-2) == F(1, 2)*(2*x-1)*(2*x-1)+F(7, 2)
    assert 2 < 3

    # Horizontal and parameter Laplacians of a(a²+r)^(-3/2).
    t = a*a+r
    horizontal = 4*a*(-F(3, 2)*t+F(15, 4)*r)
    vertical = -3*a*t-6*a*t+15*a*a*a
    assert not horizontal+vertical
    assert 6*(100+r)-15*r == 600*(1-F(3, 200)*r)
    sq = (1-F(3, 2)*x)*(1-F(3, 2)*x)
    assert (1+x)*(1+x)*(1+x)-sq == 6*x+F(3, 4)*x*x+x*x*x

    # Differentiate the angular objective after removing constants.
    numerator = x*(A-x)*(2-3*x)*(2-3*x)
    derivative = (1+x)*numerator.derivative("x")-7*numerator
    cubic = (A-2*x)*(2-3*x)*(1+x)-x*(A-x)*(6*(1+x)+7*(2-3*x))
    assert derivative == (2-3*x)*cubic
    assert cubic == A*(2-21*x+12*x*x)-x*(4-22*x+9*x*x)
    assert 21**2-4*12*2 == 345
    assert 1-F(6, 9)-F(7, 7) < 0
    assert F(9, 4)*F(3, 4)**3/F(7, 4)**7 < G(F(1, 10))
    assert 3*(1+x)-7*x == 3-4*x
    assert 1+1+F(1, 2)+F(1, 6)+F(5, 96) < F(11, 4)
    assert F(3, 8*4)-F(3, 4*16) == F(3, 64)
    assert F(1, 6)-F(1, 120) == F(19, 120)
    assert F(19, 120)-F(1, 384) >= F(3, 20)
    assert 3*19*135 >= 64*120 and 3*3*144 >= 64*20
    assert 4**5*F(1, 4)**4*F(3, 4)**5 < 1 and 25*5 == 125
    assert F(22, 7)**2 < 10 and 5*F(1, 4)**2 < 1


def centered():
    for M in range(1, 129):
        width = (2*M).bit_length()
        distinct = set()
        for m in range(-M, M+1):
            residue = 0
            for j in range(width):
                scale = 1 << j
                assert (m-residue) % scale == 0
                if ((m-residue)//scale) % 2:
                    residue += scale
            assert (residue if residue <= M else residue-2**width) == m
            distinct.add(residue)
        assert len(distinct) == 2*M+1 and 2**(width-1) < len(distinct) <= 2**width
        assert sum(m == m % 2 for m in range(-M, M+1)) == 2
    assert [(-1)**(m % 2) for m in (-4, -3, 3, 4)] == [1, -1, -1, 1]
    assert [(-1)**(((m-1)//2) % 2) for m in (-1, 1)] == [-1, 1]


def G(x):
    return x*(1-3*x/2)**2/(1+x)**7


class Refine(Exception):
    pass


@dataclass(frozen=True)
class Bounds:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def scale(self, a):
        return Bounds(*sorted((self.lo*a, self.hi*a)))

    def complement(self):
        return Bounds(1-self.hi, 1-self.lo)

    def root(self):
        a = isqrt(floor(self.lo*S*S))
        b = isqrt(floor(self.hi*S*S))
        b += b*b < self.hi*S*S
        return Bounds(F(a, S), F(b, S))

    def contains_grid(self, unit):
        first = (floor(self.lo*unit), ceil(self.lo*unit))
        if first != (floor(self.hi*unit), ceil(self.hi*unit)):
            raise Refine("grid endpoints")
        return first


def less(x, y):
    if not isinstance(x, Bounds):
        x = Bounds(x, x)
    if not isinstance(y, Bounds):
        y = Bounds(y, y)
    if x.hi < y.lo:
        return True
    if x.lo >= y.hi:
        return False
    raise Refine("comparison")


def optimum(A):
    a, b = F(0), min(A/2, F(1, 6))
    for _ in range(BITS):
        x = (a+b)/2
        sign = A*(2-21*x+12*x*x)-x*(4-22*x+9*x*x)
        if not sign:
            a = b = x
            break
        if sign > 0:
            a = x
        else:
            b = x
    x = Bounds(a, b)
    u = x.scale(1/A)
    h = scaled_g(x)
    return x, u, Bounds(4*(1-u.hi)*h.lo/A, 4*(1-u.lo)*h.hi/A)


def scaled_g(x):
    a, b = x.lo, x.hi
    assert 0 < a <= b < F(2, 3)
    return Bounds(a*G(b)/b, b*G(a)/a)


@cache
def series(y):
    assert 1 <= y <= 2
    t = (y-1)/(y+1)
    a, b = floor(t*S), ceil(t*S)
    low, high = a, b
    lo_sum = hi_sum = 0
    for i in range(BITS//2):
        lo_sum += (2*low)//(2*i+1)
        hi_sum -= (-2*high)//(2*i+1)
        low = low*a*a//(S*S)
        high = -((-high*b*b)//(S*S))
    # high bounds S*t^(2k+1), and 2/(1−t²) ≤ 9/4.
    hi_sum += ceil(F(9*high, 4*(2*i+3)))
    return Bounds(F(lo_sum, S), F(hi_sum, S))


@cache
def logarithm(x):
    assert x >= 1
    power = max(0, x.numerator.bit_length()-x.denominator.bit_length())
    if 2**power > x:
        power -= 1
    reduced = series(F(x, 2**power))
    ln2 = series(F(2))
    return Bounds(reduced.lo+power*ln2.lo, reduced.hi+power*ln2.hi)


def whole(x):
    n = ceil(x.hi)
    if x.lo <= n-1:
        raise Refine("integer cost")
    return n


def repeats(D, width, inverse):
    cost = 0
    for j in range(width):
        x = 5*D*D/4**j
        bound = F(1, 4**(j+1)*inverse**2)
        odd = 1
        while x**odd > bound:
            odd += 2
        assert x**odd <= bound and (odd == 1 or x**(odd-2) > bound)
        cost += odd
    return cost


def budget(j, M, r, rate):
    D = F(2)**j
    leaf = (ceil(F((2*M+1)*(r-1), r))-1).bit_length()
    assert r*2**(leaf-1) < (2*M+1)*(r-1) <= r*2**leaf

    def pair_cost(goal):
        x = logarithm(goal)
        n = whole(Bounds(x.lo/rate.hi, x.hi/rate.lo))
        assert (n-1)*rate.hi < x.lo <= x.hi <= n*rate.lo
        return n

    lower_pair = pair_cost(F(r*r, 4*(r-1)))
    upper_pair = pair_cost(F(r*r, 4))
    left = logarithm(1+4*r).scale(max(1, D*D))
    right = logarithm(4*M*r)
    cost = Bounds(max(left.lo, right.lo), max(left.hi, right.hi))
    random, finite = [whole(cost.scale(c)) for c in (135, 144)]
    width = (2*M).bit_length()
    odd = repeats(D, width, r) if D <= F(1, 4) else 0
    lower = max(leaf, lower_pair)
    upper = min(random, finite, odd or random)
    if r*D*D <= 1:
        upper = min(upper, width)
        assert upper <= width
    assert 0 < lower <= upper and 0 < lower_pair <= upper_pair
    return [j, M, r, leaf, lower_pair, upper_pair, random, finite, width, odd,
            lower, upper, int(r*D*D <= 2), int(r*D*D <= 4)]


def compute():
    angles, costs, forecasts = [], [], {}
    previous, bounds = None, {}
    below, crossing = [], []
    guarantees = [[], []]
    root = Bounds(F(345), F(345)).root()
    maximum = scaled_g(Bounds((21-root.hi)/24, (21-root.lo)/24)).scale(100)

    def challenge(x):
        return less(F(370, 100), x) and less(x, F(372, 100))

    forecasts["limiting contrast"] = challenge(maximum)
    for j in range(-8, 17):
        D = F(2)**j
        x, u, H = optimum(D*D/25)
        square = H.root()
        score = Bounds((1+square.lo)/2, (1+square.hi)/2)
        large = H.scale(D*D)
        small = H.complement().scale(1/(D*D))
        assert less(0, x) and less(x, F(1, 6)) and less(0, u) and less(u, F(1, 2))
        assert less(0, H) and not less(25/(25+D*D), H)
        assert less(F(1, 2), score) and less(score, 1)
        if previous is not None:
            a, b, c, d = previous
            assert less(a, x) and less(u, b) and less(H, c) and less(d, large)
        previous = x, u, H, large
        if less(H, F(1, 2)):
            below.append(D)
        if j <= -4:
            forecasts["small offset", j] = less(F(199, 1000), small) and less(small, F(1, 5))
        if j >= 7:
            forecasts["large offset", j] = challenge(large)
        columns = (x, u, H, score, small if j < 0 else large)
        angles.append([j, *(v for col in columns for v in col.contains_grid(10**12))])
        rate = Bounds(logarithm(1/(1-H.lo)).lo, logarithm(1/(1-H.hi)).hi)
        for M in LIMITS:
            last = None
            for r in RECIPROCALS:
                row = budget(j, M, r, rate)
                costs.append(row)
                for earlier in (last, bounds.get((M, r))):
                    if earlier:
                        assert all(row[k] >= earlier[k] for k in range(4, 8))
                last = bounds[M, r] = row
                if M == 2**32 and r == 100:
                    if row[4] > row[3]:
                        crossing.append(D)
                    for index in (0, 1):
                        if row[12+index]:
                            guarantees[index].append(D)
                    if j >= 7:
                        forecasts["pair ratio", j] = 24*row[4] < 10*row[5] < 25*row[4]
                        forecasts["menu ratio", j] = 970*row[4] < row[7] < 1010*row[4]
    forecasts["first below half"] = below[:1] == [4]
    forecasts["first pair above leaf"] = crossing[:1] == [8]
    for label, ds in zip(("parity", "sign"), guarantees):
        forecasts[label] = ds[-1:] == [F(1, 8)]
    return angles, costs, forecasts


def save(file, names, rows, count):
    assert len(rows) == count and all(len(row) == len(names.split()) for row in rows)
    with (HERE/file).open("w", newline="", encoding="ascii") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(rows)


def main():
    global BITS, S
    if not __debug__:
        raise SystemExit("Enable assertions.")
    identities()
    centered()
    for BITS in (192, 384, 768):
        S = 2**BITS
        series.cache_clear()
        logarithm.cache_clear()
        try:
            angles, costs, tests = compute()
            break
        except Refine as issue:
            print("Undecided at", BITS, "bits", issue)
    else:
        raise SystemExit("Unresolved bounds.")
    save("angles.csv", "j x_lo x_hi u_lo u_hi H_lo H_hi score_lo score_hi Z_lo Z_hi", angles, 25)
    save("budgets.csv", "j M r leaf pair_lo pair_hi continuous finite B repeats lower upper parity sign",
         costs, 225)
    print("384 checked 128 centered ranges, 25 angles and 225 budgets at", BITS, "bits")
    print("Misses", [key for key, ok in tests.items() if not ok])


if __name__ == "__main__":
    main()
