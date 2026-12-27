"""Independently verify the cost bounds, root brackets and signed comparisons."""
import argparse
import csv
import hashlib
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


BASE = Path(__file__).resolve().parent
STEP = Q(1, 10**14)
ROUND = 1 << 320
A, B = Q(9, 20), Q(11, 20)
FAIL = []


def rows(path, heading, count):
    with path.open("r", newline="", encoding="ascii") as f:
        table = csv.reader(f)
        assert next(table) == heading.split()
        result = [tuple(map(int, row)) for row in table]
    assert len(result) == count and all(len(r) == len(heading.split()) for r in result)
    return result


def earlier():
    path = BASE/"coefficients.csv"
    if not path.exists():
        path = BASE.parent/"427-drift"/path.name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406")
    data = rows(path, "index low24 high24", 14)
    assert all(i == k and x < y for k, (i, x, y) in enumerate(data))
    sc = 10**24
    for j in (1, 2):
        opposite = 3-j
        slow, fast = data[4][opposite], data[5][j]
        t, r = data[6][j], data[7][j]
        assert 0 < slow < fast < 2*slow
        assert t > 0 and sc < r < 1001*sc//1000
        if j == 1:
            assert t <= fast-slow and r*slow <= sc*fast
        else:
            assert t >= fast-slow and r*slow >= sc*fast
    return [tuple(Q(x, sc) for x in data[k][1:]) for k in (1, 5, 6, 7)]


def circle():
    lo = hi = Q(0)
    for k in (2, 3):
        val = sum(Q((-1)**i*4, (2*i+1)*k**(2*i+1)) for i in range(128))
        lo += val
        hi += val+Q(4, 257*k**257)
    return lo, hi


@lru_cache(maxsize=256)
def log_bound(q):
    x = 1-min(q, 1/q)
    assert 0 <= x < 1
    # Horner evaluation of the first 256 terms in -log(1-x).
    lo = hi = 0
    for j in range(256, 0, -1):
        lo = (x*(lo+Q(ROUND, j)))//1
        hi = -(x*(-hi-Q(ROUND, j))//1)
    small = Q(lo, ROUND)
    large = Q(hi, ROUND)+x**257/(257*(1-x))
    return (small, large) if q >= 1 else (-large, -small)


def expo(t):
    assert abs(t) <= 1
    # First bound exp(-|t|) by the sums of degree 65 and 64.
    z = abs(t)
    a, b, lower, upper = z*ROUND//1, -(-z*ROUND//1), ROUND, ROUND
    x = y = ROUND
    for j in range(1, 66):
        x = a*x//(j*ROUND)
        y = -(-b*y//(j*ROUND))
        if j % 2:
            lower -= y
            if j < 65:
                upper -= x
        else:
            lower += x
            upper += y
    if t > 0:
        return Q(ROUND, upper), Q(ROUND, lower)
    return Q(lower, ROUND), Q(upper, ROUND)


@lru_cache(maxsize=256)
def raised(q, p):
    x, y = log_bound(q)
    return expo(x*p)[0], expo(y*p)[1]


def test(name, passed):
    if not passed:
        FAIL.append(name)


def adjacent(saved, end):
    return (saved[end]-end)*STEP, (saved[end]+1-end)*STEP


def certify(saved, end, lo, hi):
    a, b = adjacent(saved, end)
    assert lo <= hi
    if end:
        assert a < lo <= hi <= b
    else:
        assert a <= lo <= hi < b


def check_roots(table, p, v, end):
    def mark(s):
        a = raised(B, p)
        b = raised(A, p)
        c = raised(1-s, v)
        return s*(a[0]+b[0])-c[1], s*(a[1]+b[1])-c[0]

    a, b = adjacent(table[6], end)
    assert mark(A)[1] < 0 and mark(B)[0] > 0
    assert mark(a)[1] < 0 and mark(b)[0] > 0
    lo, hi = raised(B/A, p)
    a, b = adjacent(table[7], end)
    assert A-B*lo < 0 and A+Q(3, 10) > (B-Q(3, 10))*hi
    assert A+a < (B-a)*lo and A+b > (B-b)*hi


def check_costs(fields, table, verbose):
    n, rates, delta, exponents = fields
    period = circle()
    times = [94, 96, 320, 1000, 1000000, 1160000, 1170000, 1200000]
    for j in range(2):
        p, v = exponents[j], exponents[1-j]
        lower, upper = adjacent(table[0], j)
        assert 0 < lower
        mult = (2*rates[j]+Q(1, 2))**2*8*n[j]
        assert lower**2 < mult*period[0] <= mult*period[1] < upper**2
        bound = Q(10**16, 2**51)/(STEP*table[0][1-j])
        certify(table[1], j, bound, bound)
        lo, hi = raised(B/A, p)
        certify(table[2], j, B*lo-A, B*hi-A)
        certify(table[3], j, B-A/lo, B-A/hi)
        x, y = raised(A, p)
        u, w = raised(B, p)
        certify(table[4], j, 1/(y+w), 1/(x+u))
        x, y = raised(Q(1, 2), p)
        certify(table[5], j, 1/(2*y), 1/(2*x))
        check_roots(table, p, v, j)
        product = STEP**2*table[0][j]*table[7][j]
        certify(table[8], j, product, product)
        x, y = log_bound(B/A)
        cert = delta[1-j]*10**6
        certify(table[9], j, x/cert, y/cert)
        for k, t in enumerate(times, 10):
            x, y = expo(delta[j]*t)
            certify(table[k], j, x/(1+x), y/(1+y))

    tab = [(STEP*x, STEP*y) for x, y in table]
    for index, low, high in ((0, "2.4", "2.5"), (1, "1.7", "1.9"),
                             (2, "0", ".23"), (3, "0", ".19"),
                             (7, ".100000018", ".100000019"),
                             (8, ".24", ".25"), (9, "1.16", "1.17"),
                             (10, ".5000040", ".5000041")):
        test(("cost", index), Q(low) < tab[index][0] < tab[index][1] < Q(high))
    test("sign", A-tab[2][1] > Q(1, 5) and B-tab[3][1] > Q(1, 5))
    test("convex", tab[4][1] < tab[5][0])
    test("location", 4 < 10**10*(Q(1, 2)-tab[6][1])
         and 10**10*(Q(1, 2)-tab[6][0]) < 5)
    test("start", tab[10][0] > Q(1, 2))
    for k in range(11, 18):
        test(("increasing", k), tab[k-1][1] < tab[k][0])
    test("clock", tab[15][1] < B < tab[16][0])
    if verbose:
        print("437 costs in 10^-14", table)


def check_shifts(exponents, costs, verbose):
    data = rows(BASE/"balance.csv", "j leftlo lefthi rightlo righthi lo hi side", 21)
    sides = []
    for idx, (j, a, b, c, d, x, y, side) in enumerate(data):
        assert j == idx-10
        s = Q(1, 2)+Q(j, 10**10)
        for k, p in enumerate(exponents):
            low, high = raised(1-s, p)
            gl, gh = s/high, s/low
            lc, hc = raised(B, p)
            lr, hr = raised(A, p)
            certify((a, b), k, lc*gl-A, hc*gh-A)
            certify((c, d), k, B-hr*gh, B-lr*gl)
            assert -A-hc*gh <= -A-lc*gl < -A
            assert -B-hr*gh <= -B-lr*gl < -B
        assert 0 < a < b <= a+6 and 0 < c < d <= c+6
        assert (b < c and side == 0) or (d < a and side == 1)
        assert (x, y) == ((a, b) if side == 0 else (c, d))
        test(("below", j), y < costs[7][0])
        if idx:
            test(("left", j), data[idx-1][2] < a)
            test(("right", j), d < data[idx-1][3])
        sides.append(side)
    test("one switch", sides == sorted(sides) and set(sides) == {0, 1})
    test("winner", max(r[6] for r in data if r[0] != -5) < data[5][5])
    if verbose:
        print("437 smaller side", sides, "largest lower bound", max((r[5], r[0]) for r in data))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    source = earlier()
    costs = rows(BASE/"costs.csv", "index lo hi", 18)
    assert all(k == idx and 0 < b-a <= 6 for idx, (k, a, b) in enumerate(costs))
    values = [row[1:] for row in costs]
    check_costs(source, values, args.details)
    check_shifts(source[-1], values, args.details)
    print("437 checked both root endpoints, 18 cost rows and 21 signed comparisons")
    print("437 misses", FAIL)
