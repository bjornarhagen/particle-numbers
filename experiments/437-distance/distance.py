"""Bound the cost of moving the two anchors along a single complete orbit."""
import csv
import hashlib
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
HASH = "cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406"
TICK = 10**14
GRID = 2**288
L, R = F(9, 20), F(11, 20)
TIMES = (94, 96, 320, 1000, 1000000, 1160000, 1170000, 1200000)
MISSES = []


def inputs():
    path = HERE/"coefficients.csv"
    if not path.is_file():
        path = HERE.parent/"427-drift"/path.name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == HASH
    with path.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == ["index", "low24", "high24"]
        data = []
        for i, row in enumerate(rows):
            index, lo, hi = map(int, row)
            assert index == i and lo < hi
            data.append((F(lo, 10**24), F(hi, 10**24)))
    assert len(data) == 14
    norm = data[1]
    lam, fast, gap, rho = data[4:8]
    assert norm[0] > 0 and 0 < lam[0] < lam[1] < fast[0] < fast[1] < 2*lam[0]
    assert 0 < gap[0] <= fast[0]-lam[1] < fast[1]-lam[0] <= gap[1]
    assert 1 < rho[0] <= fast[0]/lam[1] < fast[1]/lam[0] <= rho[1] < F("1.001")
    return norm, fast, gap, rho


def series_atan(x):
    s = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(128))
    return s, s+x**257/257


def pi():
    a, b = series_atan(F(1, 5))
    c, d = series_atan(F(1, 239))
    return 16*a-4*d, 16*b-4*c


@lru_cache(maxsize=256)
def logarithm(q):
    z = (q-1)/(q+1)
    assert -1 < z < 1
    v = sum(2*z**(2*i+1)/(2*i+1) for i in range(96))
    r = 2*abs(z)**193/(193*(1-z*z))
    return F(((v-r)*GRID)//1, GRID), F(-(-(v+r)*GRID//1), GRID)


def exponential(x):
    assert abs(x) <= 1
    low = abs(x)*GRID//1
    high = -(-abs(x)*GRID//1)
    a = b = lo = hi = GRID
    for n in range(1, 65):
        a = a*low//(n*GRID)
        b = -(-b*high//(n*GRID))
        if x < 0 and n % 2:
            lo, hi = lo-b, hi-a
        else:
            lo, hi = lo+a, hi+b
    error = 2*(-(-b*high//(65*GRID)))
    return F(lo-error, GRID), F(hi+error, GRID)


@lru_cache(maxsize=256)
def power(q, rho):
    assert q > 0 and rho > 1
    x, y = logarithm(q)
    return q*exponential((rho-1)*x)[0], q*exponential((rho-1)*y)[1]


def root(q):
    m = isqrt(q*GRID**2//1)
    assert m*m <= q*GRID**2 < (m+1)**2
    return F(m, GRID), F(m+1, GRID)


def rounded(lo, hi):
    a, b = lo[0]*TICK//1, -(-hi[1]*TICK//1)
    assert a <= lo[0]*TICK <= lo[1]*TICK < a+1
    assert b-1 < hi[0]*TICK <= hi[1]*TICK <= b
    assert 0 < b-a <= 6
    return a, b


def scaled(pair, factor, shift=0):
    return tuple(factor*x+shift for x in pair)


def bisect(a, b, interval):
    def sign(i):
        lo, hi = interval(F(i, TICK))
        assert lo <= hi and (lo > 0 or hi < 0)
        return 1 if lo > 0 else -1
    left, right = int(a*TICK), int(b*TICK)
    assert sign(left) == -1 and sign(right) == 1
    while left+1 < right:
        mid = (left+right)//2
        if sign(mid) < 0:
            left = mid
        else:
            right = mid
    return left, right


def comparison(u, v):
    a0, a1 = power(R, u)
    b0, b1 = power(L, u)
    k = 1/(a1+b1), 1/(a0+b0)

    def first(s):
        x, y = power(1-s, v)
        return s-k[1]*y, s-k[0]*x

    low, high = power(R/L, u)

    def second(d):
        return L+d-(R-d)*high, L+d-(R-d)*low

    return k, bisect(L, R, first), bisect(F(0), F(3, 10), second)


def all_costs(norm, fast, gap, rho):
    circle = pi()
    length = [scaled(root(32*circle[i]*norm[i]), fast[i]+F(1, 4)) for i in range(2)]
    lb = rounded(*length)
    a, b = [F(x, TICK) for x in lb]
    ratio = F(10**16, 2**51)
    bound = rounded((ratio/b,)*2, (ratio/a,)*2)
    left = rounded(*(scaled(power(R/L, p), R, -L) for p in rho))
    right = rounded(*(tuple(R-L*y for y in reversed(power(L/R, p))) for p in rho))
    k0, s0, d0 = comparison(*rho)
    k1, s1, d1 = comparison(*rho[::-1])
    k = rounded(k0, k1)
    # g(.5)=2**rho/2. Round the final quantity directly.
    half = rounded(*(scaled(power(F(2), p), F(1, 2)) for p in rho))
    s = s0[0], s1[1]
    d = d0[0], d1[1]
    assert 0 < s[1]-s[0] <= 6 and 0 < d[1]-d[0] <= 6
    maximum = rounded((a*d[0]/TICK,)*2, (b*d[1]/TICK,)*2)
    crossing = rounded(*(scaled(logarithm(R/L), 1/(10**6*x)) for x in reversed(gap)))
    costs = [lb, bound, left, right, k, half, s, d, maximum, crossing]

    for t in TIMES:
        weights = []
        for x in gap:
            lo, hi = exponential(-t*x)
            weights.append((1/(1+hi), 1/(1+lo)))
        costs.append(rounded(*weights))
    assert len(costs) == 18
    return costs


def shifts(rho):
    rows = []
    for j in range(-10, 11):
        s = F(1, 2)+F(j, 10**10)
        plus = [scaled(power(R/(1-s), p), s) for p in rho]
        minus = [scaled(power(L/(1-s), p), s) for p in rho]
        for i in (0, 1):
            assert -plus[i][0]-L < -L and -minus[i][0]-R < -R
        left = rounded(*(scaled(v, 1, -L) for v in plus))
        right = rounded(*(tuple(R-x for x in reversed(v)) for v in minus))
        low, high = min(left[0], right[0]), min(left[1], right[1])
        assert left[1] < right[0] or right[1] < left[0]
        assert low > 0 and high > low
        rows.append((j, *left, *right, low, high, int(high == right[1])))
    return rows


def verify(costs, moves):
    def check(name, ok):
        if not ok:
            MISSES.append(name)

    def inside(i, lo, hi):
        a, b = costs[i]
        check(("range", i), F(lo)*TICK < a < b < F(hi)*TICK)

    inside(0, "2.4", "2.5")
    inside(1, "1.7", "1.9")
    inside(2, 0, ".23")
    inside(3, 0, ".19")
    for i, anchor in enumerate((L, R), 2):
        check(("negative", i), costs[i][1] < (anchor-F(".2"))*TICK)
    check("ratio", costs[4][1] < costs[5][0])
    inside(6, ".4999999995", ".4999999996")
    inside(7, ".100000018", ".100000019")
    inside(8, ".24", ".25")
    inside(9, "1.16", "1.17")
    inside(10, ".5000040", ".5000041")
    prior = TICK//2
    for t, (x, y) in zip(TIMES, costs[10:]):
        check(("rise", t), x > prior)
        check(("crossing", t), y < R*TICK if t <= 1160000 else x > R*TICK)
        prior = y
    for m, n in zip(moves, moves[1:]):
        check(("adjacent", n[0]), m[2] < n[1] and m[3] > n[4])
    check("side", sum(m[-1] != n[-1] for m, n in zip(moves, moves[1:])) == 1)
    for m in moves:
        check(("cost", m[0]), m[6] < costs[7][0])
        if m[0] != -5:
            check(("best", m[0]), m[6] < moves[5][5])


def write(name, columns, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    fields = inputs()
    costs = all_costs(*fields)
    moves = shifts(fields[-1])
    verify(costs, moves)
    write("costs.csv", "index lo hi", ((i, *row) for i, row in enumerate(costs)))
    write("balance.csv", "j leftlo lefthi rightlo righthi lo hi side", moves)
    print("437 costs in 10^-14", costs)
    print("437 misses", MISSES)
