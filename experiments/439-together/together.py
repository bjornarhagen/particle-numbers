"""Bracket the coupled means and compare the bright-run and full-list bounds."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
J_LIST = (400, 576, 1024, 1600, 2304, 4096)
UNIT = 1 << 288
SCALE = 10**18
Z_SCALE = 1 << 64
ARC_SCALE = 10**24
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

    def agrees(self, other):
        return self.lo <= other.hi and other.lo <= self.hi

    def root(self):
        a, b = self.lo*UNIT, self.hi*UNIT
        x, y = isqrt(a), isqrt(b)+1
        assert 0 < x*x <= a <= b < y*y
        return Bounds(x, y)

    def nearest(self):
        n = (self.lo*SCALE+UNIT//2)//UNIT
        assert (2*n-1)*UNIT < 2*self.lo*SCALE <= 2*self.hi*SCALE < (2*n+1)*UNIT
        return n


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


def cutoff(J):
    D = (J+2)//3
    assert J <= 3*D < J+3
    return D, 1-F(D-2, J)


def length(position, width, epsilon):
    """Use distance from the start along the arch."""
    if 0 < position < width:
        sine = trig(position/width)[0]
        power = sine*sine*(2/width)
    else:
        power = interval(0)
    return ((power+epsilon**2)/(1+epsilon**2)).root()


def weights(J, b):
    _, L = cutoff(J)
    G = 1-L*F(J, J-2)
    eps = F(1, 10**b)
    assert 2*eps < G*(G+F(1, J))/32
    width = F(J-2, J)
    r = [length(F(j-2, J), width, eps) for j in range(J)]
    assert all(x > 0 for x in r)
    cells = [r[j]*r[(j+1) % J] for j in range(J)]
    bright = cells[J//4+1:3*J//4+1]
    assert len(bright) == J//2
    total = sum(cells)
    diff = 2*sum(bright)-total
    marked = [cells[i] for i in (-1, 0, 1, 2)]
    assert marked[0].agrees(marked[3]) and marked[1].agrees(marked[2])
    assert 25*len(marked) <= J and all(x < F(15, 1000) for x in marked)
    assert F(984, 1000) < total/J < F(1016, 1000) and diff/J > F(58, 100)
    return total, diff, marked


def coefficients(J, support, z):
    s, c = trig(F(1, J))
    changes = [trig(z/2)]*3+[trig(-3*z/2)]
    result = []
    for total, diff, cells in (support, (J, 0, [1]*4)):
        I = sum(w*x for w, (x, y) in zip(cells, changes))
        C = sum(w*(1-y) for w, (x, y) in zip(cells, changes))
        X = diff*c-I*s+C*c
        Y = -total*s+I*c+C*s
        result.append((X, Y))
    return result


def means(J, b):
    support = weights(J, b)

    def raw(x, y, tick):
        sn, cs = trig(F(2*tick, SCALE*J))
        return x*sn+y*cs

    def sign(tick):
        (x, y), (p, q) = coefficients(J, support, F(tick, Z_SCALE))
        assert x > 0 > y and raw(x, y, 98*SCALE//100) > 0
        determinant = x*q-y*p
        assert determinant > 0 or determinant < 0
        return 1 if determinant > 0 else -1

    def speed(z):
        x, y = coefficients(J, support, F(z, Z_SCALE))[0]
        left, right = 0, 98*SCALE//100
        assert raw(x, y, left) < 0 < raw(x, y, right)
        while right-left > 1:
            mid = (left+right)//2
            value = raw(x, y, mid)
            if value < 0:
                left = mid
            else:
                assert value > 0
                right = mid
        assert raw(x, y, left) < 0 < raw(x, y, left+1)
        return left

    left, right = 0, Z_SCALE
    assert sign(left) < 0 < sign(right)
    for _ in range(64):
        mid = (left+right)//2
        if sign(mid) < 0:
            left = mid
        else:
            right = mid
    assert right == left+1 and sign(left) < 0 < sign(right)
    assert F(5, 100*Z_SCALE) < F(1, SCALE)
    return (J, b, (support[0]/J).nearest(), (support[1]/J).nearest(),
            speed(0), left, speed(left))


def collision(J, D, L, ratio, G, P):
    d = F(D, J)
    width = L/(1-G)
    edge = F(1, J)+(width-L)/2
    eps = F(1, 2**60)
    eta = eps/20
    budget = max(64*P, 8*eps)
    assert edge <= d/2 and F(2, 3) <= width < 1 and 1/width <= ratio
    assert 1-width == d-2*edge and eta < F(1, J)
    assert 0 < eps <= min(1, budget/8)
    opposite = 0
    values = []
    for j in range(J):
        s = F(j, J)
        phase = min(s/d, F(1))
        if j == 0:
            phase = eta/(4*d)
        elif j == D:
            phase = 1-eta/(4*d)
        opposite += int(phase*2 == 1)
        if phase == 1:
            values.append(interval(0))
        else:
            position = (s-d+edge) % 1
            values.append(length(position, width, eps)*trig(phase)[0])
    for j in range(D+1):
        assert values[j].agrees(values[D-j])
    peak = max(range(D//2+1), key=lambda j: values[j].lo)
    largest = values[peak]
    assert all(y < largest for j, y in enumerate(values) if j not in (peak, D-peak))
    assert largest < 2*eps+45*P and largest+eps/8 < budget
    hi = 1+largest.lo*ARC_SCALE//UNIT
    assert UNIT*(hi-1) < largest.lo*ARC_SCALE <= largest.hi*ARC_SCALE < UNIT*hi
    return peak, hi, opposite


def arcs(J):
    D, L = cutoff(J)
    for k, multiple in enumerate((0, L*F(J, J-2), F(7, 8), 1-F(1, J),
                                  1-F(1, J*J), 1, 1+F(1, J))):
        ratio = multiple/L
        G = max(F(0), 1-ratio*L)
        P = G*(G+F(1, J))
        radius = P/32
        lost = 0
        if ratio and G:
            minimum = J*(1-G/4-radius)/ratio
            h = 1+floor(minimum)
            assert 0 <= h-1 <= minimum < h
            if h <= J:
                lost = J-h+2
        if G:
            assert 1-3*F(lost, J) >= (G+F(1, J))/4
        extra = (-1, 0, 0) if k < 2 else collision(J, D, L, ratio, G, P)
        row = (J, k, D, ratio.numerator, ratio.denominator,
               floor(ARC_SCALE*radius), lost, *extra)
        yield row, P


def compute():
    pairs, spans, forecasts, previous = [], [], {}, {}
    for J in J_LIST:
        for b in (3, 9):
            row = means(J, b)
            pairs.append(row)
            c0, z, c = row[4:]
            forecasts["angle", J, b] = 72*Z_SCALE < 100*z < 100*(z+1) < 75*Z_SCALE
            forecasts["speed", J, b] = 77*SCALE < 100*(c-1) < 100*(c+2) < 79*SCALE
            forecasts["smaller", J, b] = c+2 < c0
            if b in previous:
                old_z, old_c = previous[b]
                forecasts["rotation up", J, b] = old_z+1 < z
                forecasts["speed up", J, b] = old_c+2 < c-1
            previous[b] = z, c
        for row, P in arcs(J):
            spans.append(row)
            k, D = row[1:3]
            lost, peak, hi, opposite = row[6:]
            if k == 1:
                forecasts["length", J, k] = 10*lost < J
            if k >= 2:
                forecasts["opposite", J, k] = opposite == 1
                if k <= 4:
                    low, high = {2: (2, 4), 3: (11, 14), 4: (24, 27)}[k]
                    forecasts["ratio", J, k] = low*P*ARC_SCALE < hi-1 < hi < high*P*ARC_SCALE
                if k in (3, 4):
                    forecasts["peak", J, k] = peak == 1
                    forecasts["length", J, k] = lost == D-1
                if k >= 5:
                    forecasts["peak", J, k] = peak*2 == D
    assert len(pairs) == 12 and len(spans) == 42
    return pairs, spans, [key for key, ok in forecasts.items() if not ok]


def save(name, headings, lines):
    with (BASE/name).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headings.split())
        writer.writerows(lines)
    print("439", name, len(lines))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pairs, spans, misses = compute()
    save("means.csv", "J b S18 E18 c018 z64 c18", pairs)
    save("arcs.csv", "J k D kn kd safe24 lost peak half24 opposite", spans)
    print("Forecast misses", misses)
