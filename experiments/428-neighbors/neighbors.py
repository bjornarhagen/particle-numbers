"""428. Neighbor-step means and the exact complex ambiguity boundary."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}
UNIT = 10**9
S = 1 << 168


class Box:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        other = box(other)
        return Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        other = box(other)
        terms = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Box(min(terms)//S, -(-max(terms)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        assert other.lo > 0
        return self*Box(S*S//other.hi, -(-S*S//other.lo))

    def overlap(self, other):
        return self.lo <= other.hi and other.lo <= self.hi

    def rounded(self):
        answer = (self.lo*UNIT+S//2)//S
        assert answer == (self.hi*UNIT+S//2)//S
        return answer


def box(x):
    if isinstance(x, Box):
        return x
    return Box(floor(S*x), ceil(S*x))


def pi():
    def angle(q):
        value = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(128))
        return Box(floor(value*S), ceil((value+F(1, 257*q**257))*S))

    return 16*angle(5)-4*angle(239)


PI = pi()


@lru_cache(maxsize=4096)
def sine(turn):
    # Angles are rational multiples of pi. Reduce to the first quadrant.
    t = turn % 2
    sign = 1 if t < 1 else -1
    t %= 1
    t = min(t, 1-t)
    if t == 0 or t == F(1, 2):
        return box(sign if t else 0)
    x = PI*t
    m = (x.lo+x.hi)//2
    assert 0 < m < 2*S
    # Evaluate the odd Taylor polynomial at m/S by nested products.
    y = m*m
    low = high = S
    for k in range(46, 0, -2):
        den = S*S*k*(k+1)
        low, high = S+(-high*y//den), S-low*y//den
    error = max(m-x.lo, x.hi-m)+ceil(F(2**49*S, factorial(49)))
    return sign*Box(low*m//S-error, -(-high*m//S)+error)


def phase(turn):
    return sine(F(1, 2)-turn), sine(turn)


def rotate(z, q):
    x, y = z
    c, d = q
    return c*x-d*y, d*x+c*y


def distances(j, t, beta):
    first = sine(t+beta)
    return {k: (k*first-(j-k)*sine(k*t/(j-k)-beta))/j
            for k in range(1, j//2+1)}


def witness(j, k, t, beta, margin, eta, lower):
    a, b = -t, k*t/(j-k)
    assert k*a+(j-k)*b == 0 and 0 < b < t
    x, y = phase(a)
    u, v = phase(b)
    re, im = (k*x+(j-k)*u)/j, (k*y+(j-k)*v)/j
    first, left = rotate((re, im), phase(-beta))
    second, right = rotate((re, -im), phase(beta))
    assert first.overlap(second) and first.lo > 0 and second.lo > 0
    assert left.overlap(-right)
    gap = (right-left)/2
    assert gap.overlap(margin)
    if lower:
        assert right.lo > eta.hi and left.hi < -eta.hi and gap.lo > eta.hi
    else:
        assert right.hi < eta.lo and left.lo > -eta.lo and gap.hi < eta.lo


def crossing(j, case):
    beta = F(1, 2*j if case == 1 else j)
    eta = box(F(case == 2, j))
    p = max(x for x in PRIMES if x < j//4)
    assert p+1 <= j//4 and (p+1) % 2 == 0 and p+1 not in PRIMES
    cap = F(3, 8) if j < 196 else F(1, 4)
    x, k = PI*cap, j//3
    y = x*x*x
    bound = (1-F(k, j-k)**2)*y/6-y*x*x/120
    assert (k*bound/j-PI*beta).lo > 0 and sine(beta).lo > eta.hi

    def evaluate(tick):
        return distances(j, F(2*tick, j*UNIT), beta)

    lo, hi = 0, int(j*UNIT*cap/2)
    while hi-lo > 1:
        mid = (lo+hi)//2
        candidates = evaluate(mid)
        if min(v.lo for v in candidates.values()) > eta.hi:
            lo = mid
        else:
            assert min(v.hi for v in candidates.values()) < eta.lo
            hi = mid
    low, high = evaluate(lo), evaluate(hi)
    k = min(low, key=lambda i: low[i].hi)
    assert 2*k < j and hi < UNIT*p and 2*hi < j*UNIT*cap
    assert low[k].lo > eta.hi and high[k].hi < eta.lo
    assert all(high[i].lo > low[k].hi for i in high if i != k)
    assert all(high[i].hi < low[i].lo for i in low)
    for tick, values in ((lo, low), (hi, high)):
        witness(j, k, F(2*tick, j*UNIT), beta, values[k], eta, tick == lo)
    return p, k, lo


def precision(j):
    a = 2*PI/j
    c, s = phase(F(2, j))
    limit = sine(F(1, j))*c
    half = j//2
    direct = distances(j, F(2, j), F(1, j))
    assert direct[half].overlap(limit)
    assert all(value.lo > limit.hi for k, value in direct.items() if k != half)
    signs = [-1]*half+[1]*half
    assert sum(signs) == 0 and any(signs[i] == -signs[i-1] for i in range(j))

    def bits(radius):
        b = 1
        while radius.lo <= S >> b:
            b += 1
        assert S >> b < radius.lo <= radius.hi < S >> (b-1)
        return b

    loss, tail = a*a/2, a*a*a/6
    gap = (a-loss)*sine(F(1, 4))-2*tail
    budgets = bits(limit), bits(gap/2), bits(s*s/2)
    return budgets, loss, tail, gap


def intervals(j, bits, loss, tail, gap):
    bounds = []
    for n in range(1, j//4+1):
        c, s = phase(F(2*n, j))
        projected = (c-s)*sine(F(1, 4))
        pos = Box(max(0, projected.lo), max(0, projected.hi))
        neg = Box(min(0, projected.lo), min(0, projected.hi))
        tilted = projected-pos*loss-tail, projected-neg*loss+tail
        plain = c*c if n == 1 else c-loss, c if 4*n < j else c+tail
        row = tilted, plain
        if bounds:
            for i in range(2):
                separation = bounds[-1][i][0]-row[i][1]
                assert separation.lo > 2*(S >> bits[i+1])
                if i == 0:
                    assert separation.lo > gap.hi
        bounds.append(row)
    return bounds


def pulse(j):
    b = F(1, 3)
    x, y = phase(F(2, j))
    c = (1-b*b)/(1-b**j)
    u, v = 1-b*b*x, b*b*y
    denominator = u*u+v*v
    factor = box(c*c*(1-b**(2*j)))/denominator
    last = b*b-2*c*b**j
    return factor*u+last*x, factor*v-last*y


def read_wave(j, shape, bounds, bits):
    z = pulse(j) if shape else (box(1), box(0))
    u, v = z
    absolute = Box(min(abs(v.lo), abs(v.hi)), max(abs(v.lo), abs(v.hi)))
    margin = u*sine(F(1, j))-absolute*phase(F(1, j))[0]
    assert (v.lo >= 0 or v.hi <= 0) and margin.lo > S >> bits[0]
    for n, (tilted, plain) in enumerate(bounds, 1):
        x, y = rotate(z, phase(F(2*n, j)))
        projected = (x-y)*sine(F(1, 4))
        norm = x*x+y*y
        if shape:
            assert norm.hi < S
        else:
            assert norm.lo <= S <= norm.hi
        assert tilted[0].hi < projected.lo and projected.hi < tilted[1].lo
        assert plain[0].hi < x.lo
        if not shape and 4*n < j:
            assert plain[1].overlap(x)
        else:
            assert x.hi < plain[1].lo
        yield (n, int(n in PRIMES), *(w.rounded() for w in (x, y, projected, v, margin)))


def save(name, keys, rows):
    with (BASE/name).open("w", newline="") as stream:
        output = csv.writer(stream, lineterminator="\n")
        output.writerow(keys.split())
        output.writerows(rows)


def main():
    limits, readings = [], []
    for m in (4, 7, 8, 10):
        n = m*m
        j = 4*n
        bits, loss, tail, gap = precision(j)
        bounds = intervals(j, bits, loss, tail, gap)
        for case in range(3):
            limits.append((m, n, j, case, *crossing(j, case), *bits, j, j*n))
        for shape in (0, 1):
            for row in read_wave(j, shape, bounds, bits):
                readings.append((m, shape, *row))
    assert len(limits) == 12 and len(readings) == 458
    save("limits.csv", "M N J case p k delta9 complex_bits tilt_bits real_bits "
         "products bank", limits)
    save("readings.csv", "M shape n prime real9 imag9 tilt9 side9 distance9", readings)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
