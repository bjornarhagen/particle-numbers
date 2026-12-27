"""444. Angle envelopes and mirrored groups on four fixed grids."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent
W = 1 << 224
Z = 1 << 96
Q = F(1, Z)
SIZES = (10, 20, 40, 80)
MENU = {20: (3,), 40: (4,), 80: (4, 5)}
SIMPLE = tuple(F(x, 1000) for x in (1650, -445, 84))


class Open(Exception):
    """A required comparison or proposal was not resolved."""


def require(ok, why):
    if not ok:
        raise Open(why)


def pi():
    def atan(q):
        s = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(128))
        return s, s+F(1, 257*q**257)

    a, b = atan(5)
    c, d = atan(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    assert lo*W//1 == hi*W//1
    return F(lo*W//1, W)


P = pi()  # P <= pi < P+1/W.
assert W*12**161 < factorial(161)


def nearest(x):
    return (x+F(1, 2))//1


def snap(x):
    return F(nearest(x*Z), Z)


def units(x, scale):
    assert (x*scale).denominator == 1
    return int(x*scale)


@lru_cache(maxsize=4096)
def trig(x, cosine=False):
    # Through degree 160. Integer positive Taylor terms in units of 1/W.
    # Each floor loses <1 unit, amplified by at most exp(12) < 3**12.
    # The tail costs <1. Argument rounding, including use of P in
    # place of pi, costs <10 units by the unit derivative bound.
    require(abs(x) <= 12, "angle range")
    a = abs(x)*W//1
    v = W if cosine else a
    value = v
    sign = -1
    for j in range(2 if cosine else 3, 161, 2):
        v = v*a*a//(W*W*j*(j-1))
        value += sign*v
        sign = -sign
        if not v:
            break
    if not cosine and x < 0:
        value = -value
    pad = 81*3**12+16
    stride = W//Z
    i = (value+stride//2-pad)//stride
    require(i == (value+stride//2+pad)//stride, "trig rounding")
    return F(i, Z)


def assemble(matrix, rhs=None):
    # Elimination with a right-hand column, or with the full identity.
    n = len(matrix)
    rows = []
    for i, row in enumerate(matrix):
        right = [F(int(i == j)) for j in range(n)] if rhs is None else [F(rhs[i])]
        rows.append(list(map(F, row))+right)
    for i in range(n):
        p = next((j for j in range(i, n) if rows[j][i]), None)
        if p is None:
            raise ZeroDivisionError("singular")
        rows[p], rows[i] = rows[i], rows[p]
        row = rows[i] = [a/rows[i][i] for a in rows[i]]
        for j, line in enumerate(rows):
            if i != j and line[i]:
                rows[j] = [x-line[i]*y for x, y in zip(line, row)]
    return [row[n:] for row in rows] if rhs is None else [row[n] for row in rows]


def grid(size):
    n = size**2
    j = 4*n
    p = n-3
    primes = set(range(2, n+1))
    for x in range(2, size+1):
        primes.difference_update(range(2*x, n+1, x))
    assert max(primes) == p and p % 2 and p+1 not in primes
    assert F(2*p+1, j) == F(1, 2)-F(5, j)
    assert 0 < 5*(P+Q) < 32 and j*P/2 > 32
    return p


def direct_pair():
    # Direct signs of D. All errors in endpoints involving pi are
    # covered by Q, including the rounding of the trig functions.
    bounds = []
    signs = []
    for tick in (79947792770, 79947792771):
        beta = P/400
        v = (2*F(tick, 10**9)+1)*beta
        r = (v-5*beta)/4
        sv, sr = trig(v), trig(r)
        require(sr > Q and sv > Q, "pair denominator")
        a, b = (sv-Q)/(4*(sr+Q)), (sv+Q)/(4*(sr-Q))
        va, vb = trig(2*v), trig(2*r)
        terms = [4*s*(2*t*t-1) for s in (vb-Q, vb+Q) for t in (a, b)]
        lo, hi = va-Q-max(terms), va+Q-min(terms)
        require(hi < 0 or lo > 0, "pair sign")
        signs.append(lo > 0)
        bounds.append((v, r, v-r-2*beta))
    require(signs[0] != signs[1], "direct pair signs")
    (v, r, x), (v1, r1, x1) = bounds
    require(0 < r < r1 < P/2 and 0 < x < x1 < P, "pair interval")
    require(v1+Q < 195*P/400 and v1+P/400+Q < P/2, "pair arc")
    # r,v increase in (0,pi/2) and x increases in (0,pi).
    require(trig(x, True)+Q < (trig(v)-Q)/(4*(trig(r1)+Q)), "pair cosine")
    require(trig(v1)+Q < 4*(trig(r)-Q), "pair C")


def roots(weights, b):
    # At U/Z, Z**l times T_l is integral.
    d = len(weights)
    terms = [units(a, 1000*Z)*i*Z**(d-i) for i, a in enumerate(weights, 1)]
    target = 1000*Z**(d+1)

    def positive(x):
        u = units(trig(x, True), Z)
        prev, cur = 1, u
        total = target
        for val in terms:
            total -= val*cur
            prev, cur = cur, 2*u*cur-Z*Z*prev
        return total >= 0

    mesh = [j*b/64 for j in range(65)]
    signs = list(map(positive, mesh))
    points = []
    for i in range(64):
        if signs[i] == signs[i+1]:
            continue
        lo, hi = mesh[i:i+2]
        for step in range(60):
            mid = (lo+hi)/2
            if positive(mid) == signs[i]:
                lo = mid
            else:
                hi = mid
        points.append(snap((lo+hi)/2))
    require(len(points) == d, "stationary proposal count")
    return list(reversed(points))


def certify(weights, points, arc):
    radius = F(1, 2**56)
    coeff = [l*a for l, a in enumerate(weights, 1)]
    pad = Q*sum(map(abs, coeff))
    ceiling = arc-Q
    for x in points:
        require(0 < x-radius < x+radius < ceiling, "stationary bracket")
        ceiling = x-radius
        values = [1-sum(a*trig(l*t, True) for l, a in enumerate(coeff, 1))
                  for t in (x-radius, x+radius)]
        require(min(values) < -pad and max(values) > pad, "stationary signs")


def proposal(d, arc, simple=False):
    b = snap(arc)
    if simple:
        yield SIMPLE
        pts = roots(SIMPLE, b)
        certify(SIMPLE, pts, arc)
        yield [b]+pts
        return
    angles = [b]+[snap(b*trig(F(i, 2*d+1)*P, True)) for i in range(1, d+1)]
    for step in range(7):
        system = [[trig(l*x) for l in range(1, d+1)]+[(-1)**i]
                  for i, x in enumerate(angles)]
        try:
            weights = tuple(map(snap, assemble(system, angles)[:-1]))
        except ZeroDivisionError:
            raise Open("singular coefficient proposal") from None
        if step == 6:
            yield weights
        angles = [b]+roots(weights, b)
    certify(weights, angles[1:], arc)
    yield angles


def extrema(weights, angles):
    w = sum(map(abs, weights))
    lipschitz = 1+sum(l*abs(a) for l, a in enumerate(weights, 1))
    pad = w*Q+lipschitz/2**56
    end = P/2-sum(a*(0, 1, 0, -1)[l % 4] for l, a in enumerate(weights, 1))
    boxes = [(end-Q, end+Q)]
    for x in angles[1:]:
        residual = x-sum(a*trig(l*x) for l, a in enumerate(weights, 1))
        boxes.append((residual-pad, residual+pad))
    signed = [(-hi, -lo) if i % 2 else (lo, hi) for i, (lo, hi) in enumerate(boxes)]
    lower = min(a for a, b in signed), min(b for a, b in signed)
    errors = [(max(0, a, -b), max(b, -a)) for a, b in boxes]
    e = max(a for a, b in errors), max(b for a, b in errors)
    return lower, e


def tick(interval):
    left, right = (x*10**10//1 for x in interval)
    require(left == right, "angle floor")
    return left


def enough(j, e4, error, w):
    a, b = error
    if j*b+e4*w/4 < P:
        return 1
    require(j*a+e4*w/4 > P+Q, "report allowance")
    return 0


def angles(d, short, test, pending):
    arc = P/2
    weights, l10, e10 = (), 0, 0
    w, error = F(0), None
    try:
        seq = proposal(d, arc, short)
        weights = next(seq)
        w = sum(map(abs, weights))
        points = next(seq)
        low, high = extrema(weights, points)
        l10, e10 = tick(low), tick(high)
        error = high
        if short:
            assert w == F(2179, 1000)
            test("direct error", high[1] < F(55, 10000))
        else:
            test(f"alternation {d}", low[0] > 0 and high[1]-low[0] < F(1, 10**10))
            if d == 3:
                test("refined error", high[1] < F(45, 10000))
    except Open as exc:
        pending.append(("envelope", d, short, str(exc)))
    stored = [units(a, 1000*Z) for a in weights]+[0]*(6-len(weights))
    return (*stored, w*10**10//1, l10, e10), w, error


def targets(d, e4):
    return [snap(P)]+[F((-1)**(l+1)*e4, 4) for l in range(1, d+1)]


def residual(points, masses, right):
    f = [sum(x*m for x, m in zip(points, masses))-right[0]]
    h = [masses]
    for l, goal in enumerate(right[1:], 1):
        f.append(sum(m*trig(l*x) for m, x in zip(masses, points))-goal)
        h.append([l*m*trig(l*x, True) for m, x in zip(masses, points)])
    return f, h


def contracts(points, masses, right, j):
    d = len(points)-1
    radius = F(1, 2**40)
    total = sum(map(abs, masses))
    h = P/2-5*P/j
    require(all(not h <= x+radius < h+F(1, W) for x in points), "arc comparison")
    if not all(radius < x and x+radius < h for x in points):
        return False
    f, matrix = residual(points, masses, right)
    inverse = assemble(matrix)
    c = max(sum(map(abs, row)) for row in inverse)
    return (2*c*(max(map(abs, f))+(total+1)*Q) < radius and
            2*c*total*d*(Q+d*radius) < 1)


@lru_cache(maxsize=None)
def seed(j, d):
    seq = proposal(d, P/2-F(32, j))
    next(seq)
    return next(seq)


def mirror(size, e4, d, pending):
    j, p = 4*size*size, size*size-3
    angles0, m = [], []
    accepted = 0
    try:
        angles0 = seed(j, d)
        matrix = [angles0]+[[trig(l*x) for x in angles0] for l in range(1, d+1)]
        goals = targets(d, e4)
        try:
            real = assemble(matrix, goals)
        except ZeroDivisionError:
            raise Open("singular mass proposal") from None
        m = list(map(nearest, real))
        if all(m) and sum(map(abs, m)) <= j:
            try:
                for _ in range(8):
                    if max(map(abs, angles0)) > 2:
                        break
                    f, h = residual(angles0, m, goals)
                    correction = assemble(h, f)
                    angles0 = [snap(x-v) for x, v in zip(angles0, correction)]
                else:
                    if max(map(abs, angles0)) <= 2:
                        accepted = int(contracts(angles0, m, goals, j))
            except ZeroDivisionError:
                accepted = 0
    except Open as exc:
        accepted = -1
        pending.append((size, e4, d, str(exc)))

    angles0 = [units(x, Z) for x in angles0]+[0]*(6-len(angles0))
    mass = m+[0]*(6-len(m))
    return (size, j, p, e4, d, *mass, sum(map(abs, m)), *angles0, accepted)


def save(name, header, data):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def main():
    assert snap(P) == snap(P+F(1, W))
    assert snap(P/2) == snap((P+F(1, W))/2)
    # 32/J is not necessarily dyadic. Check each shifted endpoint.
    for size in SIZES:
        grid(size)
        b = P/2-F(8, size**2)
        assert snap(b) == snap(b+F(1, W))

    missed, pending = [], []

    def test(key, ok):
        if not ok:
            missed.append(key)

    try:
        direct_pair()
        direct = True
    except Open as exc:
        pending.append(("two", str(exc)))
        direct = False

    coeffs = [110, -894, 1780, -1008]
    for u, sign in zip((0, F(2, 5), F(4, 5), 1), (1, -1, 1, -1)):
        t = sum(x*u**i for i, x in enumerate(coeffs))
        assert sign*t > 0
        assert t == 1000*(1-SIMPLE[0]*u-2*SIMPLE[1]*(2*u**2-1)
                          -3*SIMPLE[2]*(4*u**3-3*u))

    table = []
    passed = {}
    for rule in (0, 1):
        orders = range(2, 7) if rule else (3,)
        data = {d: angles(d, rule == 0, test, pending) for d in orders}
        if rule and all(data[d][1] for d in orders):
            test("increasing W", all(data[d][1] > data[d-1][1] for d in range(3, 7)))
        for size in (SIZES if rule else (10,)):
            j = 4*size*size
            for e4 in (0, 1):
                for d in orders:
                    key = rule, size, e4, d
                    fields, weight, error = data[d]
                    ok = -1
                    if error:
                        try:
                            ok = enough(j, e4, error, weight)
                        except Open as exc:
                            pending.append((key, str(exc)))
                    if not rule and ok >= 0:
                        test(key, ok == 1)
                    passed[key] = ok
                    table.append((rule, size, j, e4, d, j*d, *fields, ok))

    rows = []
    for size in MENU:
        for e4 in (0, 1):
            for d in MENU[size]:
                row = mirror(size, e4, d, pending)
                rows.append(row)
                if row[-1] >= 0:
                    test(("mirror", size, e4, d), row[-1] == 1 if d < 5 else row[11] > row[1])

    for size, actual in zip(SIZES, (3, 4, 5, 5)):
        for e4 in (0, 1):
            results = [passed[1, size, e4, d] for d in range(2, 7)]
            upper = min((d for d, flag in enumerate(results, 2) if flag == 1), default=7)
            if -1 not in results[:upper-1]:
                test(("upper", size, e4), upper == actual)
            matches = [r for r in rows if r[0] <= size and r[3] <= e4]
            lower = max([3 if direct else 1]+[r[4]+1 for r in matches if r[-1] == 1])
            if direct and all(r[-1] >= 0 for r in matches):
                test(("lower", size, e4), lower == actual)

            old = {10: 4, 20: 4, 40: 5, 80: 6}[size]
            cap = min(upper, old)
            if size == 10 and passed[0, size, e4, 3] == 1:
                cap = min(cap, 3)
            assert max(3, lower) <= cap
            print("M", size, "4e", e4, "orders", max(3, lower), "through", cap)

    assert len(table) == 42 and len(rows) == 8
    save("envelopes.csv", "rule M J e4 d products A1 A2 A3 A4 A5 A6 W10 L10 E10 pass", table)
    save("mirrors.csv", "M J p e4 d m0 m1 m2 m3 m4 m5 S w0 w1 w2 w3 w4 w5 code", rows)
    print("444 forecast misses", missed)
    print("444 unresolved", pending)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
