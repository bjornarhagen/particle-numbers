"""444. Independent audit via doubled angles, binomial sums and determinants."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
WORK = 2**232
D = 2**96                   # Stored angle scale
A = 1000*D                  # Stored coefficient scale
S = D*A                     # Residual scale
X = 2**40                   # Stationary radius in angle units
Y = 2**56                   # Contraction radius in angle units
T = 10**10
SHORT = (1650*D, -445*D, 84*D)


class Unknown(Exception):
    """A proposal, interval or rounding could not be verified."""


def need(condition):
    if not condition:
        raise Unknown()


def read(name, keys, count):
    with (HERE/name).open(newline="") as stream:
        header, *rows = csv.reader(stream)
    assert len(rows) == count and header == keys.split()
    result = []
    for row in rows:
        vals = tuple(map(int, row))
        assert len(row) == len(header) and [str(x) for x in vals] == row
        result.append(vals)
    return iter(result)


def rounded(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def pi():
    v = guard = Q(0)
    for n in (2, 3):
        for k in range(128):
            v += Q(4*(-1)**k, (2*k+1)*n**(2*k+1))
        guard += Q(4, 257*n**257)
    i = v*WORK//1
    assert (v+guard)*WORK//1 == i
    return Q(i, WORK), Q(i+1, WORK)


PL, PH = pi()
PD = rounded(PL*D)
assert PD == rounded(PH*D)
assert WORK*3**80 < 2**80*factorial(80)
assert WORK*3**81 < 2**81*factorial(81)


@lru_cache(maxsize=8192)
def circle(x):
    # At x/8 use 40 terms. The next terms each cost <1 working
    # unit. Individual unit rounding errors grow in the Taylor
    # recurrence by at most exp(1.5) < 9 in total contribution.
    # Include argument rounding and the width of [PL, PH].
    need(abs(x) <= 12)
    small = rounded(x*WORK/8)
    a = small*small
    u, v = WORK, abs(small)
    c, s = u, v
    for k in range(1, 40):
        b = WORK*WORK*(2*k)
        u = u*a//(b*(2*k-1))
        v = v*a//(b*(2*k+1))
        c += (-1)**k*u
        s += (-1)**k*v
    if small < 0:
        s = -s
    # <400 units per coordinate so far. Each doubling amplifies
    # by <5, then one additional unit covers integer truncation.
    guard = 400
    for _ in range(3):
        c, s = (c*c-s*s)//WORK, 2*c*s//WORK
        guard = 5*guard+1

    def encode(val):
        stride = WORK//D
        i = (2*(val-guard)+stride)//(2*stride)
        need(2*(val+guard) < (2*i+1)*stride)
        return i

    return encode(c), encode(s)


def labels(m):
    n = m*m
    marked = {l*r for l in range(2, n+1) for r in range(2, n//l+1)}
    p = max(set(range(2, n+1))-marked)
    j = 4*n
    assert p == n-3 and (p+1) % 2 == 0 and p+1 in marked
    assert 4*p+2 == j-10
    assert PL*(2*p+1) > 0 and PH/2-Q(32, j) < PL*(2*p+1)/j
    assert 0 < PL/2-Q(32, j)
    return p


def old_test():
    # Clear 4 sin r. Compute the sign of D times its square.
    signs = []
    ends = []
    for k in (79947792770, 79947792771):
        t = Q(k, 10**9)
        v, r = (2*t+1)*PL/400, (t-2)*PL/800
        x = v-r-PL/200
        assert 0 < v < PL*195/400 and v+PL/400 < PL/2
        assert 0 < r < PL/2 and 0 < x < PL
        sv = circle(v)[1]
        sr = circle(r)[1]
        assert sv > 1 and sr > 1
        b, c = circle(v*2)[1], circle(r*2)[1]
        vals = []
        for y in (sv-1, sv+1):
            for z in (4*(sr-1), 4*(sr+1)):
                for t2 in (b-1, b+1):
                    for t3 in (c-1, c+1):
                        vals.append(t2*z*z-4*t3*(2*y*y-z*z))
        need(min(vals) > 0 or max(vals) < 0)
        signs.append(min(vals) > 0)
        ends.append((sv, sr, circle(x)[0]))
    (sv0, sr0, c0), (sv1, sr1, c1) = ends
    # Monotone v,r and x imply the sine minima are on the
    # left, as is the maximum cosine.
    need(c0 >= c1 and D*(sv0-1) > 4*(sr1+1)*(c0+1))
    need(sv1+1 < 4*(sr0-1))
    need(signs[0] != signs[1])


def determinant(matrix):
    # Integer expansion along successive rows, sharing minors.
    n = len(matrix)
    parts = {0: 1}
    for row in matrix:
        nxt = {}
        for mask, value in parts.items():
            for j, entry in enumerate(row):
                bit = 1 << j
                if not mask & bit:
                    parity = bin(mask >> (j+1)).count("1") % 2
                    key = mask | bit
                    nxt[key] = nxt.get(key, 0)+(-1)**parity*entry*value
        parts = nxt
    return parts[(1 << n)-1]


def cramer(matrix, target):
    den = determinant(matrix)
    if not den:
        raise ZeroDivisionError
    answer = []
    for col in range(len(matrix)):
        altered = [list(row) for row in matrix]
        for i, val in enumerate(target):
            altered[i][col] = val
        answer.append(Q(determinant(altered), den))
    return answer


def inverse_bound(matrix):
    den = abs(determinant(matrix))
    if not den:
        raise ZeroDivisionError
    n = len(matrix)
    sums = []
    for j in range(n):
        remove = [row[:j]+row[j+1:] for row in matrix]
        sums.append(sum(abs(determinant(remove[:i]+remove[i+1:])) for i in range(n)))
    # The matrix here stores D times the actual Jacobian approximation.
    return Q(max(sums)*D, den)


def sign_polynomial(coefs, u):
    # Sign after clearing all powers of D in the binomial formula.
    acc = A
    for l, h in enumerate(coefs, 1):
        poly = sum(comb(l, 2*i)*u**(l-2*i)*(u*u-D*D)**i for i in range(l//2+1))
        acc = D*acc-l*h*poly
    return acc


def sign_grid(coeff, top):
    # Work from the endpoint downward. All sample locations are
    # rational, and the final centers are stored as multiples of 1/D.
    def nonnegative(t):
        return sign_polynomial(coeff, circle(t)[0]) >= 0

    result = [top]
    pieces = [Q(j*top, 64*D) for j in range(64, -1, -1)]
    vertex = list(map(nonnegative, pieces))
    for j in range(64):
        if vertex[j] == vertex[j+1]:
            continue
        left, right = pieces[j+1], pieces[j]
        for _ in range(60):
            mid = (left+right)/2
            if nonnegative(mid) == vertex[j]:
                right = mid
            else:
                left = mid
        result.append(rounded((left+right)*D/2))
    need(len(result) == len(coeff)+1)
    return result


def bracket(coeff, values, arc):
    need(values[-1] > X and values[1]+X < arc*D)
    need(all(a-b > 2*X for a, b in zip(values[1:], values[2:])))
    pad = sum(i*abs(h) for i, h in enumerate(coeff, 1))

    def gradient(t):
        return S-sum(l*h*circle(Q(l*t, D))[0] for l, h in enumerate(coeff, 1))

    for x in values[1:]:
        up, low = gradient(x+X), gradient(x-X)
        need((up > pad and low < -pad) or (up < -pad and low > pad))


def build(d, j, initial, coeff):
    cut = Q(32, j) if j else 0
    lo, hi = PL/2-cut, PH/2-cut
    end = rounded(lo*D)
    need(end == rounded(hi*D))
    if initial:
        coeff[:] = SHORT
        angles = sign_grid(coeff, end)
    else:
        angles = [end]
        for i in range(1, d+1):
            u = circle(i*PL/(2*d+1))[0]
            angles.append(rounded(Q(end*u, D)))
        for k in range(7):
            system = []
            for i, x in enumerate(angles):
                row = [circle(Q(l*x, D))[1] for l in range(1, d+1)]
                system.append(row+[(-1)**i*D])
            try:
                solution = cramer(system, angles)
            except ZeroDivisionError:
                raise Unknown() from None

            updated = [1000*rounded(x*D) for x in solution[:-1]]
            if k == 6:
                coeff[:] = updated
            angles = sign_grid(updated, end)
    bracket(coeff, angles, lo)
    return angles


def limits(c, points):
    total = sum(map(abs, c))
    e = total+X*(A+sum(l*abs(h) for l, h in enumerate(c, 1)))
    v = A*points[0]-D*sum((-1)**i*h for i, h in enumerate(c[::2]))
    alternating = [(v-A, v+A)]
    absolute = [(max(0, abs(v)-A), abs(v)+A)]
    for i, x in enumerate(points[1:], 1):
        residual = A*x-sum(h*circle(Q(l*x, D))[1] for l, h in enumerate(c, 1))
        val = (-1)**i*residual
        alternating.append((val-e, val+e))
        absolute.append((max(0, abs(val)-e), abs(val)+e))
    low = [min(column) for column in zip(*alternating)]
    high = [max(column) for column in zip(*absolute)]
    return low, high


def floor10(pair):
    a, b = pair
    need(a*T//S == b*T//S)
    return a*T//S


def polynomial(d, original, score):
    coeff, high = [], None
    l10 = e10 = 0
    key = (int(not original), d)
    try:
        locations = build(d, None, original, coeff)
        low, maximum = limits(coeff, locations)
        l10, e10 = floor10(low), floor10(maximum)
        high = maximum
        if original:
            assert 1000*sum(map(abs, coeff)) == 2179*A
            score("short error", high[1]*10000 < 55*S, True)
        else:
            score(("alternating", d), low[0] > 0 and T*(high[1]-low[0]) < S, True)
            if d == 3:
                score("proposed error", high[1]*10000 < 45*S, True)
    except Unknown:
        score(("polynomial", key), False)
    w = sum(map(abs, coeff))
    return tuple(coeff+[0]*(6-len(coeff))+[w*T//A, l10, e10]), w, high


def mirror_system(centers, m, wanted):
    rows = [[D*x for x in m]]
    rhs = [sum(x*k for x, k in zip(centers, m))-wanted[0]]
    for l in range(1, len(m)):
        terms = [circle(Q(l*x, D)) for x in centers]
        rows.append([l*k*c for k, (c, _) in zip(m, terms)])
        rhs.append(sum(k*s for k, (_, s) in zip(m, terms))-wanted[l])
    return rows, rhs


def certify(j, v, m, wanted):
    d = len(m)-1
    active = sum(map(abs, m))
    top = Q(max(v)+Y, D)
    lo = Q(j-10, 2*j)
    need(not PL*lo <= top < PH*lo)
    if top >= PL*lo or min(v) <= Y or active > j:
        return False
    h, rhs = mirror_system(v, m, wanted)
    c = inverse_bound(h)
    movement = 2*c*(max(map(abs, rhs))+active+1)
    derivative = 2*c*active*d*(1+d*Y)
    return movement < Y and derivative < D


@lru_cache(maxsize=None)
def starts(j, d):
    return build(d, j, False, [])


def mirror(size, e4, d, p):
    sites = 4*size**2
    goal = [PD]+[(-1)**i*e4*(D//4) for i in range(d)]
    w, m = [], []
    code = 0
    try:
        w = starts(sites, d)
        matrix = [w]+[[circle(Q(l*v, D))[1] for v in w] for l in range(1, d+1)]
        try:
            m = [rounded(x) for x in cramer(matrix, goal)]
        except ZeroDivisionError:
            raise Unknown() from None
        if 0 not in m and sum(map(abs, m)) <= sites:
            try:
                iterations = 0
                while iterations < 8 and all(abs(x) <= 2*D for x in w):
                    h, error = mirror_system(w, m, goal)
                    delta = cramer(h, error)
                    w = [rounded(x-D*u) for x, u in zip(w, delta)]
                    iterations += 1

                if iterations == 8 and max(map(abs, w)) <= 2*D:
                    code = int(certify(sites, w, m, goal))
            except ZeroDivisionError:
                code = 0
    except Unknown:
        code = -1
    row = [size, sites, p, e4, d]+m+[0]*(6-len(m))+[sum(map(abs, m))]
    return tuple(row+w+[0]*(6-len(w))+[code])


def envelope(size, d, rule, e4, data):
    j = 4*size*size
    fields, w, high = data
    flag = -1
    if high:
        lo = 4*j*high[0]+D*e4*w
        hi = 4*j*high[1]+D*e4*w
        if hi < 4*PL*S:
            flag = 1
        elif lo > 4*PH*S:
            flag = 0
    return rule, size, j, e4, d, d*j, *fields, flag


def audit(details):
    misses, unresolved, hit = [], [], 0

    def score(key, success, forecast=False):
        nonlocal hit
        if success:
            hit += 1
        elif forecast:
            misses.append(key)
        else:
            unresolved.append(key)

    grids = (10, 20, 40, 80)
    last = {size: labels(size) for size in grids}
    try:
        old_test()
        exact_pair = True
    except Unknown:
        exact_pair = False
    score("two harmonics", exact_pair)
    signs = []
    for v in (0, Q(2, 5), Q(4, 5), 1):
        numerator = 110-894*v+1780*v*v-1008*v**3
        assert numerator and 1000*sign_polynomial(SHORT, D*v) == numerator*A*D**3
        signs.append(numerator > 0)
    score("cubic signs", signs == [True, False, True, False])

    upper = read("envelopes.csv", "rule M J e4 d products A1 A2 A3 A4 A5 A6 W10 L10 E10 pass", 42)
    lower = read("mirrors.csv", "M J p e4 d m0 m1 m2 m3 m4 m5 S w0 w1 w2 w3 w4 w5 code", 8)

    upper_checks, lower_checks = {}, {}
    for rule in (0, 1):
        degrees = (2, 3, 4, 5, 6) if rule else (3,)
        data = {d: polynomial(d, not rule, score) for d in degrees}
        if rule:
            weights = [data[d][1] for d in degrees]
            if all(weights):
                score("weights", weights == sorted(set(weights)), True)
        for size in (grids if rule else grids[:1]):
            for e4 in range(2):
                for d in degrees:
                    key = (rule, size, e4, d)
                    expected = envelope(size, d, rule, e4, data[d])
                    row = next(upper)
                    score(("envelope", key), row == expected and row[-1] != -1)
                    if details:
                        print(*row)
                    upper_checks[key] = expected[-1]
                    if rule == 0 and expected[-1] >= 0:
                        score(("direct reading", e4), expected[-1] == 1, True)

    for size, ds in ((20, (3,)), (40, (4,)), (80, (4, 5))):
        for e4 in range(2):
            for d in ds:
                expected = mirror(size, e4, d, last[size])
                row = next(lower)
                key = size, e4, d
                score(("mirror", key), row == expected and row[-1] >= 0)
                lower_checks[key] = expected[-1]
                if details:
                    print(*row)
                if expected[-1] >= 0:
                    forecast = expected[11] > 4*size**2 if d == 5 else expected[-1] == 1
                    score(("sites", key), forecast, True)

    for size, expected, old in zip(grids, (3, 4, 5, 5), (4, 4, 5, 6)):
        for e4 in range(2):
            limit = 7
            for d in range(2, 7):
                status = upper_checks[1, size, e4, d]
                if status == 1:
                    limit = d
                    break
            if all(upper_checks[1, size, e4, d] >= 0 for d in range(2, min(limit, 6)+1)):
                score(("first success", size, e4), limit == expected, True)

            inherited = [(d, code) for (m, e, d), code in lower_checks.items()
                         if size >= m and e4 >= e]
            floor = 1+max([2]+[d for d, code in inherited if code == 1])
            if exact_pair and all(code >= 0 for d, code in inherited):
                score(("collision order", size, e4), floor == expected, True)
            cap = min(old, limit)
            if size == 10 and upper_checks[0, 10, e4, 3] == 1:
                cap = 3
            score(("ordered bounds", size, e4), floor <= cap)
            print("M", size, "4e", e4, "orders", floor, "through", cap)
    print("444 checked 42 envelope comparisons and 8 mirror proposals.")
    print("Hits", hit)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences or failed controls before using dependent results")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
