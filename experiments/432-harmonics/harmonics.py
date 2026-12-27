"""432. Calibrate two harmonic means and bound indistinguishable waves."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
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

    def floor9(self):
        value = self.lo*UNIT//S
        assert self.hi*UNIT//S == value
        return value

    def absolute(self):
        return Box(0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi)),
                   max(abs(self.lo), abs(self.hi)))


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


def distances(j, t, beta):
    first = sine(t+beta)
    return {k: (k*first-(j-k)*sine(k*t/(j-k)-beta))/j
            for k in range(1, j//2+1)}


def trig(x, odd):
    # Radians. Double from a smaller argument only when necessary.
    assert x.lo >= 0
    if x.hi > 2*S:
        c = trig(x/2, False)
        return 2*c*trig(x/2, True) if odd else 2*c*c-1
    mid = (x.lo+x.hi)//2
    y = Box(mid, mid)
    z = y*y
    poly = box(1)
    for k in range(46 if odd else 47, 0, -2):
        poly = 1-z*poly/(k*(k+1))
    if odd:
        poly = poly*y
    error = max(mid-x.lo, x.hi-mid)+ceil(F(2**49*S, factorial(49)))
    return poly+Box(-error, error)


def sin(x):
    return trig(x, True)


def cos(x):
    return trig(x, False)


def prefix(j, lower, case):
    a = PI*2/j
    beta, eta = PI/j, box(F(case, 4*j))
    t = a*lower
    r = t+beta
    z1, z2 = r*cos(PI/5), r*cos(2*PI/5)
    c1, c2 = cos(z1), cos(z2)
    assert 2*r.hi < PI.lo and 0 < c1.lo < c1.hi < c2.lo and 2*(c1+c2).lo > S
    d = c1*c2+F(1, 2)
    a1, a2 = (c1+c2)/d, box(-1)/(4*d)
    assert a1.lo > 0 and a2.hi < 0 and (a1+2*a2).lo > 0

    def error(x):
        return (x-a1*sin(x)-a2*sin(2*x)).absolute()

    for x in (z1, z2):
        assert (a1*cos(x)+2*a2*cos(2*x)).overlap(box(1))
    values = list(map(error, (r, z1, z2)))
    worst = Box(max(v.lo for v in values), max(v.hi for v in values))
    t3 = t*t*t
    assert cos(t).lo > eta.hi
    v = (t3/24+t3*t*t/120+eta)/(cos(t)-eta)
    slack = beta-worst-(a1-a2)*eta
    assert slack.lo > 0 and 2*(t+2*v).hi < PI.lo
    k = j//3
    previous = ((j-k)*sin(k*t/(j-k)-beta)-k*sin(t+beta))/j
    assert previous.lo > 0 and 8*t.hi < 3*PI.lo
    return tuple(x.floor9() for x in (worst, v, slack, previous))


def collision(j, p, lower, case):
    a = PI*2/j
    beta, eta = PI/j, box(F(case, 4*j))
    assert j % 5 == 0

    def terms(start, end):
        speed = Box(start*S//UNIT, -(-end*S//UNIT))
        v = a*speed+beta
        r = (v-5*beta)/4
        assert 0 < 2*r.lo and 2*r.hi < PI.lo
        c = (sin(v)-5*eta)/(4*sin(r))
        residual = sin(2*v)+5*eta-4*sin(2*r)*(2*c*c-1)
        return v, r, c, residual

    def sign(tick):
        value = terms(tick, tick)[-1]
        assert value.lo > 0 or value.hi < 0
        return 1 if value.lo > 0 else -1

    lo = lower*UNIT
    hi = (j//4)*UNIT-UNIT//2
    assert sign(lo) < 0 < sign(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert sign(lo) < 0 < sign(hi) and lower*UNIT < hi < p*UNIT
    v, r, c, residual = terms(lo, hi)
    limit = v-r-2*beta
    assert limit.lo > 0 and limit.hi < PI.lo
    assert cos(limit).hi < c.lo and c.hi < S
    assert residual.lo < 0 < residual.hi
    assert ((v-4*r)/5).overlap(beta)
    first = (sin(v)-4*sin(r)*c)/5
    second = (sin(2*v)-4*sin(2*r)*(2*c*c-1))/5
    # On reflection each sine changes sign, so the opposite errors work too.
    assert (first-eta).overlap(box(0)) and (second+eta).overlap(box(0))
    return hi, terms(hi, hi)[2].floor9()


def harmonic_cost(j):
    assert sin(2*PI/j).lo*4*j > S
    d = 1
    while 2**d <= j*(2*d+1):
        d += 1
    assert 2**(d-1) <= j*(2*d-1)
    total = F(0)
    for k in range(1, d+1):
        coeff = [comb(k, i)*(-1)**i for i in range(k+1)]
        product = [0]*(2*k+1)
        for i, u in enumerate(coeff):
            for l, v in enumerate(coeff):
                product[k+i-l] += u*v
        z = comb(2*k, k)
        assert product[k] == z
        weights = []
        for l in range(1, k+1):
            value = F(2*(-1)**(l+1)*comb(2*k, k-l), l*z)
            assert -value*l*z == 2*product[k-l] == 2*product[k+l]
            weights.append(value)
        total += F(1, k)
        assert sum(map(abs, weights)) == total
        for i in range(k+1):
            moment = sum(v*l**(2*i+1) for l, v in enumerate(weights, 1))
            expected = (i == 0) if i < k else F((-1)**(k+1)*factorial(2*k), z)
            assert moment == expected
    bound = PI/(4*j*total)
    bits = 1
    while (S >> bits) > bound.lo:
        bits += 1
    assert S >> bits <= bound.lo and S >> (bits-1) > bound.hi
    return d, bits, j*d


def witnesses(m):
    n = m*m
    j = 4*n
    labels = set(range(2, n+1))
    for x in range(2, m+1):
        labels.difference_update(range(2*x, n+1, x))
    p = max(labels)
    assert p < n and p % 2 and p+1 not in labels
    lower = 1
    while (20*(lower+1))**5 <= 11**5*j**4:
        lower += 1
    assert (20*lower)**5 <= 11**5*j**4 < (20*(lower+1))**5
    assert lower < p
    local = ((PI-(PI/4+PI*lower/j))/2).floor9()
    costs = harmonic_cost(j)
    for case in (0, 1):
        yield (m, n, j, case, p, lower, *prefix(j, lower, case),
               *collision(j, p, lower, case), local, 2*j, *costs)


def root3(n):
    assert n > 0
    lo, hi = 0, 1
    while hi**3 <= n:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= n < hi**3
    return lo


def predict(j, case):
    b = PI/2 if case == 1 else PI
    diff = b-int(case == 2)
    cube = 24*diff/j
    t = Box(root3(cube.lo*S*S), 1+root3(cube.hi*S*S))
    center = F(j, 3)+j*t*t*(10*b/diff-1)/360
    assert (center.lo+S//2)//S == (center.hi+S//2)//S
    return (center.lo+S//2)//S


def held_out(m, case):
    j = 4*m*m
    beta = F(1, 2*j if case == 1 else j)
    eta = box(F(int(case == 2), j))

    def evaluate(tick):
        return distances(j, F(2*tick, j*UNIT), beta)

    lo, hi = 0, j*UNIT//8
    assert sine(beta).lo > eta.hi and min(v.hi for v in evaluate(hi).values()) < eta.lo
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
    assert min(v.lo for v in low.values()) > eta.hi and high[k].hi < eta.lo
    assert all(high[i].lo > low[k].hi for i in high if i != k)
    assert all(high[i].hi < low[i].lo for i in low)
    estimate = predict(j, case)
    return m, j, case, estimate, k, k-estimate, lo


def save(name, keys, rows):
    with (BASE/name).open("w", newline="") as stream:
        output = csv.writer(stream, lineterminator="\n")
        output.writerow(keys.split())
        output.writerows(rows)


def main():
    pairs = [row for m in (10, 20, 40, 80) for row in witnesses(m)]
    controls = [held_out(m, case) for m in (12, 15, 16, 20) for case in range(3)]
    assert len(pairs) == 8 and len(controls) == 12
    save("witnesses.csv", "M N J case p L error9 center9 slack9 one9 upper9 C9 "
         "local9 products d bits many", pairs)
    save("limits.csv", "M J case estimate k difference delta9", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
