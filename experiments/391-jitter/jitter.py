"""391. Bound the number of signed-count readings under fresh angle errors."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, comb, floor, isqrt
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent
WIDTH = F(137, 360)
SIZES = (2, 4, 8, 16, 32, 64, 128, 256, 359, 360, 361, 512,
         720, 1024, 1080, 1440, 1800, 2048, 4096)
HEADERS = ("M G_m G_k G_count G_Q A_m A_k A_count A_Q sign",
           "menu M zeros delta eta R m k count Q score_lo15 score_hi15 lower upper")


def sign_tests():
    pairs = [(1, 0), (0, 1), (F(3, 5), F(4, 5))]
    for a in map(F, (0, F(1, 8), F(1, 3), F(1, 2), 1)):
        p = (1+a)/2
        actions = []
        for (x, y), (u, v) in product(pairs, repeat=2):
            direct = ((1+a*(x*u+y*v))/2, (1+a*(x*u-y*v))/2)
            plus, minus = (1+a*x*u+y*v)/2, (1+a*x*u-y*v)/2
            assert 0 <= minus <= plus <= 1
            assert direct == (p*plus+(1-p)*minus, p*minus+(1-p)*plus)
            actions.append(direct)

        @cache
        def error(left, right, n):
            if not n:
                return min(left, right)
            return min(error(left*u, right*v, n-1)+error(left*(1-u), right*(1-v), n-1)
                       for u, v in actions)

        for b in range(4):
            masses = [comb(b, j)*p**j*(1-p)**(b-j) for j in range(b+1)]
            assert sum(masses) == 1
            tail = sum(masses[:(b+1)//2])+(0 if b % 2 else masses[b//2]/2)
            assert tail == error(F(1, 2), F(1, 2), b)


class Refine(Exception):
    pass


def require(resolved):
    if not resolved:
        raise Refine


def up(a, b):
    return -(-a//b)


def arctan(n):
    lo = hi = 0
    power = n
    for k in range(BITS):
        d = power*(2*k+1)
        if d > S:
            return lo-1, hi+1
        term = S if not k % 2 else -S
        lo += term//d
        hi += up(term, d)
        power *= n*n
    raise Refine


@cache
def log_small(a, b):
    # Enclose log(a/b) with the odd-power expansion.
    assert b <= a <= 2*b
    x, y = a-b, a+b
    low, high = S*x//y, up(S*x, y)
    l = r = 0
    for i in range(BITS//2):
        l += 2*low//(2*i+1)
        r += up(2*high, 2*i+1)
        low = low*x*x//(y*y)
        high = up(high*x*x, y*y)
    return l, r+up(2*high*y*y, (2*i+3)*(y*y-x*x))


@cache
def log_rank(k):
    n = 100*k
    j = n.bit_length()-1
    l, r = log_small(n, 1 << j)
    a, b = log_small(2, 1)
    return l+j*a, r+j*b


def sine(x, y):
    assert 0 <= x <= y < 2*S
    lo, hi = x, y
    l, r = x, y
    for k in range(1, BITS):
        d = 2*k*(2*k+1)*S*S
        l, r = l*x*x//d, up(r*y*y, d)
        if r <= 1:
            return lo-1, hi+1
        if k % 2:
            lo, hi = lo-r, hi-l
        else:
            lo, hi = lo+l, hi+r
    raise Refine


@dataclass(frozen=True)
class Entry:
    m: int
    p: int
    d: F
    e: F
    low: int
    high: int


@cache
def contrast(w, m):
    x, y = m*w[0], m*w[1]
    p = floor(x+F(1, 2))
    require(p == floor(y+F(1, 2)) and not x < p < y)
    d, e = sorted((abs(x-p), abs(y-p)))
    if e == 0:
        return Entry(m, p, d, e, 0, 0)
    sl, sr = sine(floor(d*PI[0]), ceil(e*PI[1]))
    low = sl*S//ceil(y*PI[1])
    high = up(sr*S, floor(x*PI[0]))
    require(0 < low <= high <= S)
    return Entry(m, p, d, e, low, high)


@cache
def cost(k, term, h):
    lo, hi = log_rank(k)
    return lo*S**(2*h)//term.high**(2*h), up(hi*S**(2*h), term.low**(2*h))


def rounded(lo, hi, scale=None):
    if scale is None:
        scale = S
    a = up(lo, scale)
    require(a == up(hi, scale))
    return a


def ordered(w, m):
    entries = sorted((contrast(w, j) for j in range(1, m+1)), key=lambda v: v.low)
    require(all(a.high < b.low or a.high == b.high == 0
                for a, b in zip(entries, entries[1:])))
    return entries


def measure(entries, h):
    if entries[0].high == 0:
        return (entries[0].m, 1, entries[0].m, -1), None
    best = (0, 0)
    k = 0
    for i, term in enumerate(entries, 1):
        price = cost(i, term, h)
        if price[0] > best[1]:
            best, k = price, i
        else:
            require(price[1] < best[0])
    return (entries[0].m, k, entries[k-1].m, rounded(*best)), best


def golden_step(m, item):
    if m >= 8:
        a, b = 1, 2
        while b <= m:
            a, b = b, a+b
        assert item[:3] == (a, 1, a)


def increasing(old, new):
    if not old:
        return
    if old[1] is None:
        assert new[1] is None
    elif new[1] is not None:
        if new[0][1:3] == old[0][1:3]:
            assert new[1] == old[1]
        else:
            require(new[1][0] > old[1][1])


def compare():
    prev = [None, None]
    data = []
    for m in range(2, 361):
        g = measure(ordered(GOLD, m), 1)
        a = measure(ordered((WIDTH, WIDTH), m), 1)
        golden_step(m, g[0])
        for old, new in zip(prev, [g, a]):
            increasing(old, new)
        prev = [g, a]
        assert (a[1] is None) == (m == 360)
        if a[1] is None or g[1][1] < a[1][0]:
            sign = -1
        else:
            require(g[1][0] > a[1][1])
            sign = 1
        data.append((m, *g[0], *a[0], sign))
    return data


def distances(w, m, entries):
    a = min(entries, key=lambda x: (x.d, x.m))
    b = min(entries, key=lambda x: (x.d/x.m, x.m))
    if w == GOLD:
        require(all(t == a or a.e < t.d for t in entries))
        require(all(t.p*b.m == b.p*t.m or b.e*t.m < t.d*b.m for t in entries))
        assert a.m == b.m
        r = F(m, a.m)
    else:
        r = m*b.d/(a.d*b.m) if a.d else F(0)
    if r:
        assert 1 <= r <= m
        small = 0
        for k, term in enumerate(entries, 1):
            lhs = term.low*PI[0]*w[0]
            rhs = max(2*b.e/b.m, k*a.e/m)*S*S
            require(lhs >= rhs)
            small += term.high*w[1]*b.m <= 3*b.d*S
        require(4*small >= r)
    return a.m, b.m, r


def menus(i, m):
    if i <= 2:
        return GOLD, i
    w = {3: WIDTH, 4: WIDTH+F(1, 10**8), 5: F(1, 2)+F(1, 8*m*m)}[i]
    return (w, w), 1


def resonances(widths):
    data = []
    for i in range(1, 6):
        prev = None
        for m in SIZES:
            w, h = menus(i, m)
            entries = ordered(w, m)
            blind = [t.m for t in entries if not t.high]
            assert blind == (list(range(360, m+1, 360)) if i == 3 else [])
            q, p, r = distances(w, m, entries)
            summary, price = measure(entries, h)
            if i < 5:
                increasing(prev, (summary, price))
                prev = summary, price
            if w == GOLD:
                golden_step(m, summary)
            if i in (1, 3) and m <= 360:
                j = 1 if i == 1 else 5
                assert summary == widths[m-2][j:j+4]
            first = entries[0]
            lo, hi = F(first.low, S)**h, F(first.high, S)**h
            if i == 2:
                base = contrast(GOLD, first.m)
                assert lo == F(base.low, S)**2 and hi == F(base.high, S)**2
            if price is None:
                assert blind and not r and not hi
                lower = upper = -1
            else:
                require(0 < lo <= hi <= F(1, 2))
                lower = rounded(*price, scale=16*S)
                upper = rounded(32*price[0], 32*price[1])
                assert 0 < lower <= upper
            ls, us = ((1+a)*10**15/2 for a in (lo, hi))
            require(floor(ls) == floor(us) and ceil(ls) == ceil(us))
            data.append((i, m, len(blind), q, p, str(r), *summary,
                         floor(ls), ceil(us), lower, upper))
    return data


def forecasts(widths, rows):
    switches = [b[0] for a, b in zip(widths, widths[1:-1]) if a[-1] != b[-1]]
    tests = {
        "first": widths[0][-1] > 0,
        "ten": len(switches) == 10,
        "set": switches == [3, 5, 8, 13, 21, 34, 42, 55, 113, 144],
        "42": 42 in switches,
        "rank at 42": widths[40][6] == 2,
        "early golden": all(row[2] == 1 for row in widths[:6]),
    }
    for row in rows:
        i, m = row[:2]
        if (i, m) == (3, 359):
            tests["indices"] = row[3:5] == (113, 247)
        if i == 4 and m >= 360:
            k = m//360
            tests[i, m] = row[6:9] == (360*k, k, 360)
            if m == 4096:
                term = contrast(menus(i, m)[0], row[6])
                tests["pair"] = F(26, 10**9) < F(term.low, S) and F(term.high, S) < F(28, 10**9)
        if i == 5:
            tests[i, m] = row[7] == m//2
            if m == 4096:
                w, _ = menus(i, m)
                x = cost(row[7], contrast(w, row[8]), 1)
                y = cost(1, contrast(w, row[6]), 1)
                tests["ratio"] = 264*y[1] < 100*x[0] and 100*x[1] < 266*y[0]
    print("391 changes before 360", switches)
    print("Forecast misses", [k for k, v in tests.items() if not v])


def compute():
    global BITS, S, PI, GOLD
    sign_tests()
    for BITS in (224, 448, 896):
        S = 1 << BITS
        for f in (contrast, log_rank, log_small, cost):
            f.cache_clear()
        a, b = arctan(5)
        c, d = arctan(239)
        PI = 16*a-4*d, 16*b-4*c
        r = isqrt(5*S*S)
        GOLD = F(3*S-r-1, 2*S), F(3*S-r, 2*S)
        try:
            widths = compare()
            rows = resonances(widths)
            assert (len(widths), len(rows)) == (359, 95)
            forecasts(widths, rows)
            return widths, rows
        except Refine:
            print("391 unresolved at", BITS, "bits")
    raise ArithmeticError("Unresolved comparison")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, fields, rows in zip(("widths", "resonances"), HEADERS, compute(), strict=True):
        with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
        print("391", name, len(rows))
