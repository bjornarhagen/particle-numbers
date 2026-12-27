"""Check the speed cutoffs, two-angle tests and near-collisions on three grids."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
EPS = F(1, 1 << 72)
SCALE = 10**30

# Direct interval and trigonometric bounds from experiment 439.
UNIT = 1 << 288
TAIL = ceil(F(UNIT*8**161, factorial(161)))


def interval(x):
    if isinstance(x, Bounds):
        return x
    assert isinstance(x, (int, F))
    return Bounds(floor(UNIT*x), ceil(UNIT*x))


class Bounds:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Bounds(-self.hi, -self.lo)

    def __add__(self, other):
        x = interval(other)
        return Bounds(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        x = interval(other)
        products = self.lo*x.lo, self.lo*x.hi, self.hi*x.lo, self.hi*x.hi
        return Bounds(min(products)//UNIT, -(-max(products)//UNIT))

    __rmul__ = __mul__

    def __truediv__(self, n):
        if isinstance(n, int):
            assert n > 0
            return Bounds(self.lo//n, -(-self.hi//n))
        x = interval(n)
        assert x.lo > 0
        return self*Bounds(UNIT**2//x.hi, -(-UNIT**2//x.lo))

    def __lt__(self, other):
        return self.hi < interval(other).lo

    def __gt__(self, other):
        return self.lo > interval(other).hi

    def root(self):
        a, b = self.lo*UNIT, self.hi*UNIT
        x, y = isqrt(a), isqrt(b)+1
        assert 0 < x*x <= a <= b < y*y
        return Bounds(x, y)


def inverse_tangent(q):
    s = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(128))
    return Bounds(floor(s*UNIT), ceil((s+F(1, 257*q**257))*UNIT))


PI = 16*inverse_tangent(5)-4*inverse_tangent(239)
assert 3 < PI < F(22, 7)


@lru_cache(None)
def trig(q):
    """Sine and cosine at q times pi with outward Taylor bounds."""
    if q < 0:
        s, c = trig(-q)
        return -s, c
    z = PI*q
    assert 0 <= z.lo <= z.hi <= 8*UNIT
    lo = [UNIT, 0]
    hi = [UNIT, 0]
    left = right = UNIT
    for j in range(1, 161):
        divisor = UNIT*j
        left = left*z.lo//divisor
        right = -(-right*z.hi//divisor)
        if j % 4 < 2:
            lo[j % 2] += left
            hi[j % 2] += right
        else:
            lo[j % 2] -= right
            hi[j % 2] -= left
    return Bounds(lo[1]-TAIL, hi[1]+TAIL), Bounds(lo[0]-TAIL, hi[0]+TAIL)


def cutoffs(J):
    L = F(1, 2)+F(2, J)
    limit = F(J, 2)
    assert limit*L == 1+J//4
    settings = (F(0), F(1), F(7, 8)/L, (1-F(1, J))/L, (1-F(1, J*J))/L,
                1/L, F(J, 8), limit-1, limit-F(1, J), limit, limit+1)
    tails = [F(0)]
    for q in range(1, J//2+1):
        tails.append(tails[-1]+F(1, q*q))
    for b, ratio in enumerate(settings):
        A = max(F(0), 1-2*ratio/J)
        B = max(F(0), 1-L*ratio)
        assert (A > 0) == (b < 9) == (ratio < limit)
        assert (B > 0) == (b < 5) == (ratio < 1/L)
        assert settings[5] == 1/L and settings[9] == limit
        lost = -1
        if B:
            h = ceil(J*(1-B/3)/ratio) if ratio else J+1
            lost = J-h+2 if h <= J else 0
            assert 1-2*F(lost, J) >= B/3+F(1, J)
        total = 1+PI*ratio
        top = interval(J)/(16*total)
        first = top.lo//UNIT
        assert first == top.hi//UNIT
        zero = max_p = 0
        for k in range(1, J//4):
            p = min(first, J//(8*k))
            end = J//(2*k)
            assert end+1 >= 2*p+2
            assert J*UNIT <= 16*k*(p+1)*total.lo
            assert tails[end]-tails[p] <= F(2, p+1)
            if A:
                assert 1-(2*p+2)*ratio/J > A/2
            zero += int(p == 0)
            max_p = max(max_p, p)
        tests = (J//4)*J*(J-1)//2
        row = (J, b, ratio.numerator, ratio.denominator, int(A > 0),
               int(B > 0), lost, max_p, zero, tests)
        yield row, ratio, A, B


def samples(J, width):
    """Lengths are even about zero. Include both fixed points."""
    lengths = []
    for j in range(J//2+1):
        x = F(j, J)
        square = interval(0)
        if 2*x < width:
            c = trig(x/width)[1]
            square = c*c*(2/width)
        lengths.append(((square+EPS**2)/(1+EPS**2)).root())
    return lengths


def first_rejection(J, chi, U, lengths):
    if not U.hi:
        return -1
    nu = U/128
    delta = (1-chi)/2

    def uncertainty(r):
        if nu < r:
            return nu/(2*r)
        assert r < nu
        return interval(F(1, 2))

    start = uncertainty(lengths[0])
    for h in range(1, J//4):
        t = F(h, J)
        measured = (3+delta)*t
        bound = start+uncertainty(lengths[h])+delta*t

        def passes(n):
            angle = (measured-n*t) % 1
            distance = min(angle, 1-angle)
            assert bound > distance or bound < distance
            return bound > distance

        assert passes(3)
        if not passes(4):
            return h
    return 0


@lru_cache(None)
def angle_sines(J, chi):
    eta = EPS/(16*J)
    assert eta*J < 1
    sines, opposite = [], 0
    for j in range(J//2+1):
        x = F(j, J)
        change = chi*x+2*(1-chi)*max(0, x-F(1, 4))
        if 4*j == J:
            change += (1-chi)*eta/2
        assert 0 <= 2*change <= 1
        if change*2 == 1:
            opposite += 1 if 2*j in (0, J) else 2
        sines.append(trig(change)[0])
    return sines, opposite


def approach(J, b, ratio, A, B):
    width = max(F(2, J), 1/ratio)
    assert width <= F(58, 100) and 1/width <= ratio
    lengths = samples(J, width)
    denominator = (1+PI*ratio).root()
    V = B*(B+F(1, J))
    menu = (F(1), F(1, J), F(6, J**2), F(4, J**2), F(1, J**2), F(1, J**3), F(0))
    for i, chi in enumerate(menu):
        U = interval(chi*A)/denominator
        if U > V:
            winner, R = "U", U
            tick = U.lo*SCALE//(128*UNIT)
            assert tick*128*UNIT < U.lo*SCALE <= U.hi*SCALE < (tick+1)*128*UNIT
        else:
            assert U < V or U.lo == U.hi == V == 0
            winner, R = ("V" if V else "E"), interval(V)
            tick = floor(V*SCALE/128)
        minimum = int(16*UNIT*EPS)
        nu = Bounds(max(64*R.lo, minimum), max(64*R.hi, minimum))
        assert 0 < EPS <= 1 and 16*UNIT*EPS <= nu.lo
        first = first_rejection(J, chi, U, lengths)
        sines, opposite = angle_sines(J, chi)
        values = [r*s for r, s in zip(lengths, sines)]
        peak = max(range(len(values)), key=lambda j: values[j].lo)
        best = values[peak]
        assert all(value < best for j, value in enumerate(values) if j != peak)
        assert best < 2*EPS+8*U+41*V and best+EPS/8 < nu
        upper = best.lo*SCALE//UNIT+1
        assert (upper-1)*UNIT < best.lo*SCALE <= best.hi*SCALE < upper*UNIT
        yield (J, b, i, winner, tick, first, peak, upper, opposite), V, bool(A*chi)


def compute():
    limits, trials, forecasts = [], [], {}
    for J in (400, 1600, 6400):
        for row, ratio, A, B in cutoffs(J):
            limits.append(row)
            b, lost, zero = row[1], row[6], row[8]
            if b == 1:
                forecasts["lost", J, b] = 5*lost < J
            if b in (3, 4):
                forecasts["lost", J, b] = lost == J//2-1
            forecasts["zero", J, b] = zero == (J//8 if b < 6 else J//4)-1
            if b < 2:
                continue
            for line, V, positive in approach(J, b, ratio, A, B):
                trials.append(line)
                _, _, i, winner, _, first, peak, upper, opposite = line
                if b in (3, 4):
                    last = 2 if b == 3 else 4
                    forecasts["winner", J, b, i] = winner == ("U" if i <= last else "V")
                if positive:
                    choices = {400: (1,), 1600: (3,), 6400: (10, 11)}
                    forecasts["first", J, b, i] = first in ((1,) if b >= 6 else choices[J])
                forecasts["opposite", J, b, i] = opposite == 1
                if b >= 5 and not positive:
                    forecasts["peak", J, b, i] = 2*peak == J
                if b in (3, 4) and i == 6:
                    forecasts["peak", J, b, i] = peak == J//4+1
                    low, high = (9, 11) if b == 3 else (18, 21)
                    forecasts["ratio", J, b, i] = low*V*SCALE < upper-1 < upper < high*V*SCALE
                if b in (6, 7, 8) and i == 0:
                    forecasts["peak", J, b, i] = peak == (2 if b == 6 else 1)
                    low, high = (2, F(5, 2)) if b == 6 else (9, 11)
                    scale = isqrt(J)*J**(b-6)
                    forecasts["power", J, b] = low*SCALE < (upper-1)*scale < upper*scale < high*SCALE
    assert len(limits) == 33 and len(trials) == 189
    return limits, trials, [key for key, ok in forecasts.items() if not ok]


def save(name, fields, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
    print("442", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    limits, trials, misses = compute()
    save("cutoffs.csv", "J b kn kd Apos Bpos lost pmax zero tests", limits)
    save("approach.csv", "J b i winner safe30 first peak half30 opposite", trials)
    print("Forecast misses", misses)
