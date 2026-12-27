"""432. Check the calibrated sine test, collisions and new grids."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
U = 10**9
D = 10**45


def read(name, headers, count):
    with (BASE/name).open(newline="") as stream:
        names, *rows = csv.reader(stream)
    assert names == headers.split() and len(rows) == count
    for row in rows:
        values = tuple(map(int, row))
        assert len(values) == len(names) and list(map(str, values)) == row
        yield values


def bound(a, b):
    assert a <= b
    return a*D//1, -(-b*D//1)


def fix(x):
    return bound(x, x)


def constant():
    lower, upper = F(0), F(0)
    for p in (2, 3):
        h = sum(F(4*(-1)**k, p**(2*k+1)*(2*k+1)) for k in range(128))
        lower += h
        upper += h+F(4, 257*p**257)
    return bound(lower, upper)


PI = constant()
ONE = D, D
ZERO = 0, 0


def opposite(x):
    return -x[1], -x[0]


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return add(x, opposite(y))


def mul(x, y):
    products = [a*b for a in x for b in y]
    return min(products)//D, -(-max(products)//D)


def scale(x, p, q=1):
    assert p >= 0 and q > 0
    return p*x[0]//q, -(-p*x[1]//q)


def overlaps(x, y):
    return x[0] <= y[1] and x[1] >= y[0]


def floor9(x):
    lo, hi = (v*U//D for v in x)
    assert lo == hi
    return lo


def divide(x, y):
    assert y[0] > 0
    return mul(x, (D*D//y[1], -(-D*D//y[0])))


@lru_cache(maxsize=8192)
def trig(x):
    assert 0 <= x[0] <= x[1] <= PI[1]
    x2 = mul(x, x)

    def series(term, degree):
        total = ZERO
        for k in range(24):
            total = (sub if k % 2 else add)(total, term)
            term = scale(mul(x2, term), 1, (degree+1)*(degree+2))
            degree += 2
        return total[0], total[1]+term[1]

    return series(ONE, 0), series(x, 1)


@lru_cache(maxsize=4096)
def phase(angle):
    # Argument given as a fraction of one full lap.
    q = angle % 1
    quadrant = (4*q)//1
    q -= F(quadrant, 4)
    if q == 0:
        c, s = ONE, ZERO
    else:
        x = scale(PI, 2*q.numerator, q.denominator)
        c, s = trig(x)
    for _ in range(quadrant):
        c, s = opposite(s), c
    return c, s


def means(j, k, t, rotation):
    # t, rotation are in laps. Use the two multiplicities exactly.
    left = phase(rotation-t)
    right = phase(rotation+k*t/(j-k))
    return tuple(scale(add(scale(x, k), scale(y, j-k)), 1, j)
                 for x, y in zip(left, right))


def candidate(j, k, t, beta):
    x, y = means(j, k, t, F(0))
    c, s = phase(beta)
    return sub(mul(s, x), mul(c, y))


def working(row, key, test):
    j, case, lower = row[2], row[3], row[5]
    eta = fix(F(case, 4*j))
    beta = scale(PI, 1, j)
    t = scale(beta, 2*lower)
    radius = add(t, beta)
    b = isqrt(5*D**2)
    roots = b, b+1
    x1 = scale(mul(radius, add(roots, ONE)), 1, 4)
    x2 = scale(mul(radius, sub(roots, ONE)), 1, 4)
    c1, c2 = trig(x1)[0], trig(x2)[0]
    test(key, "angle", 8*t[1] < 3*PI[0] and 2*radius[1] < PI[0])
    test(key, "cosines", 0 < c1[0] and c1[1] < c2[0] and 2*(c1[0]+c2[0]) > D)
    d1, d2 = trig(scale(x1, 2))[0], trig(scale(x2, 2))[0]
    det = scale(sub(mul(c1, d2), mul(c2, d1)), 2)
    a1 = divide(scale(sub(d2, d1), 2), det)
    a2 = divide(sub(c1, c2), det)
    test(key, "increasing", a2[1] < 0 and a1[0]+2*a2[0] > 0)
    errors = []
    for x in (x1, x2, radius):
        c, s = trig(x)
        e = sub(x, mul(s, add(a1, scale(mul(c, a2), 2))))
        lo = 0 if e[0] <= 0 <= e[1] else min(map(abs, e))
        errors.append((lo, max(map(abs, e))))
    worst = tuple(map(max, zip(*errors)))
    den = sub(trig(t)[0], eta)
    test(key, "cosine", den[0] > 0)
    t2 = mul(t, t)
    num = add(eta, scale(mul(mul(t2, t), add(scale(ONE, 5), t2)), 1, 120))
    v = divide(num, den)
    slack = sub(sub(beta, worst), mul(eta, sub(a1, a2)))
    test(key, "working radius", 2*(t[1]+2*v[1]) < PI[0] and slack[0] > 0)
    one = opposite(candidate(j, j//3, F(lower, j), F(1, 2*j)))
    test(key, "one harmonic fails", one[0] > 0)
    test(key, "four fields", row[6:10] == tuple(map(floor9, (worst, v, slack, one))))


def failure(row, key, test):
    _, n, j, case, p, lower = row[:6]
    upper, at_upper = row[10:12]
    beta = scale(PI, 1, j)
    shift = fix(F(5*case, 4*j))

    def terms(lo, hi):
        v = mul(beta, bound(1+F(2*lo, U), 1+F(2*hi, U)))
        r = scale(sub(v, scale(beta, 5)), 1, 4)
        assert r[0] > 0 and 2*r[1] < PI[0]
        cv, sv = trig(v)
        cr, sr = trig(r)
        den = scale(sr, 4)
        numerator = sub(sv, shift)
        c = divide(numerator, den)
        twice = scale(mul(cv, sv), 2)
        # Multiply F by sin(r), positive on the entire search interval.
        bracket = sub(mul(numerator, numerator), scale(mul(sr, sr), 8))
        cleared = sub(mul(add(twice, shift), sr), mul(cr, bracket))
        return cleared, c, v, r, sv, sr, cr, twice

    start, end = lower*U, n*U-U//2
    test(key, "start", terms(start, start)[0][1] < 0 < terms(end, end)[0][0])
    while end-start > 1:
        mid = (start+end)//2
        value = terms(mid, mid)[0]
        assert value[0] > 0 or value[1] < 0
        if value[0] > 0:
            end = mid
        else:
            start = mid
    test(key, "upper tick", upper == end and lower*U < upper < p*U)
    test(key, "signs", terms(upper-1, upper-1)[0][1] < 0 < terms(upper, upper)[0][0])
    test(key, "C at upper", at_upper == floor9(terms(upper, upper)[1]))
    cleared, c, v, r, sv, sr, cr, twice = terms(upper-1, upper)
    angle = sub(sub(v, r), scale(beta, 2))
    test(key, "offsets", 0 < angle[0] and angle[1] < PI[0] and
         trig(angle)[0][1] < c[0] and c[1] < D)
    test(key, "mean", j % 5 == 0 and overlaps(sub(v, scale(r, 4)), scale(beta, 5)))
    q2 = sub(scale(mul(c, c), 2), ONE)
    first = sub(sv, scale(mul(c, sr), 4))
    second = sub(twice, scale(mul(q2, mul(cr, sr)), 8))
    test(key, "opposite corrections", overlaps(cleared, ZERO) and
         overlaps(first, shift) and overlaps(second, opposite(shift)))
    test(key, "upper scale", (3*U)**5*j**4 < (5*upper)**5 < (4*U)**5*j**4, True)


def costs(row, key, test):
    j, lower = row[2], row[5]
    angle, products, d, bits, many = row[12:]
    test(key, "local", angle == floor9(scale(PI, 3*j-4*lower, 8*j)))
    test(key, "products", products == 2*j and many == d*j)
    test(key, "steady", 4*j*phase(F(1, j))[1][0] > D)
    test(key, "growth", 2**d > j*(2*d+1) and
         all(2**k <= j*(2*k+1) for k in range(1, d)))
    poly = [1]
    norm = F(0)
    for k in range(1, d+1):
        next_poly = [0]*(2*k+1)
        for i, z in enumerate(poly):
            next_poly[i] -= z
            next_poly[i+1] += 2*z
            next_poly[i+2] -= z
        poly = next_poly
        den = comb(2*k, k)
        assert poly[k] == den
        coeff = []
        for l in range(1, k+1):
            sign = 1 if l % 2 else -1
            weight = F(2*sign*comb(2*k, k+l), den*l)
            assert weight*l*den == -2*poly[k+l] == -2*poly[k-l]
            coeff.append(weight)
        norm += F(1, k)
        test((*key, k), "weights", sum(abs(x) for x in coeff) == norm)
        # The leading derivative term is x^(2k)/binom(2k,k).
        moment = sum(x*l**(2*k+1) for l, x in enumerate(coeff, 1))
        assert -(-1)**k*moment*den == factorial(2*k)
    test(key, "precision", PI[0]*2**bits >= 4*j*D*norm > PI[1]*2**(bits-1))
    test(key, "product forecast", many < 24*j, True)
    test(key, "bit forecast", bits < 18, True)


def correction(m, case, row, test):
    key = m, case
    j = 4*m*m
    estimate, k, difference, tick = row[3:]
    test(key, "grid", row[:3] == (m, j, case))
    b = scale(PI, 1, 2) if case == 1 else PI
    gap = sub(b, ONE if case == 2 else ZERO)
    # The correction after removing J/3 has cube
    # J*(10B-(B-E))^3 * 24^2 / (360^3*(B-E)).
    top = sub(scale(b, 10), gap)
    cube = scale(divide(mul(mul(top, top), top), gap), j*24**2, 360**3)
    middle = estimate-F(j, 3)
    test(key, "rounded prediction", D*(middle-F(1, 2))**3 <= cube[0] and
         D*(middle+F(1, 2))**3 > cube[1])
    beta = F(1, 4*j if case == 1 else 2*j)
    eta = fix(F(1, j)) if case == 2 else ZERO
    test(key, "tick", 0 < tick < tick+1 <= j*U//8)
    low, high = [[candidate(j, i, F(value, j*U), beta) for i in range(1, j//2+1)]
                 for value in (tick, tick+1)]
    test(key, "crossing", min(x for x, y in low) > eta[1] and high[k-1][1] < eta[0])
    test(key, "winner", 1 <= k <= j//2 and
         all(x[0] > low[k-1][1] for i, x in enumerate(high, 1) if i != k))
    test(key, "decreasing", all(x[0] > y[1] for x, y in zip(low, high)))
    test(key, "signed difference", k-estimate == difference)
    test(key, "match", k == estimate, True)
    test(key, "proportion", 3*k > j and 5*k < 2*j, True)


def replay(test, details):
    rows = read("witnesses.csv", "M N J case p L error9 center9 slack9 one9 upper9 C9 "
                "local9 products d bits many", 8)
    limits = read("limits.csv", "M J case estimate k difference delta9", 12)
    for m in (10, 20, 40, 80):
        n = m*m
        j = 4*n
        labels = set(range(2, n+1))
        labels -= {a*b for a in range(2, n+1) for b in range(2, n//a+1)}
        for case in (0, 1):
            key = m, case
            row = next(rows)
            p, lower = row[4:6]
            test(key, "parameters", row[:4] == (m, n, j, case))
            test(key, "prime", p == max(labels) and p < n and p % 2 and p+1 not in labels)
            test(key, "floor", (20*lower)**5 <= 11**5*j**4 < (20*(lower+1))**5)
            working(row, key, test)
            failure(row, key, test)
            costs(row, key, test)
            if m == 10:
                test(key, "lower forecast", lower > 60, True)
                test(key, "upper forecast", row[10] < 90*U, True)
            if case:
                test(key, "effect of noise", row[10] < exact, True)
            else:
                exact = row[10]
            if details:
                print(*row)
    for m in (12, 15, 16, 20):
        sizes = set()
        for case in range(3):
            row = next(limits)
            correction(m, case, row, test)
            sizes.add(row[4])
            if details:
                print(*row)
        test(m, "distinct sizes", len(sizes) >= 2, True)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    replay(test, details)
    print("432 checked eight harmonic designs and 12 held-out crossings.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
