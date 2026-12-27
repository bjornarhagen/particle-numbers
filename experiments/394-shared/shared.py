"""394. Fixed and adaptive sign scores, plus the cost of golden-angle errors."""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import ceil, comb, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
HEADERS = ("r b pairs fixed adaptive", "j M B K Q Q_B lower upper")


def move(j, k):
    """A four-bin histogram fits in four nibbles at these depths."""
    return (1 << (4*j), 1 << (4*k), 1 << (4*(j ^ 2)), 1 << (4*(k ^ 2)))


MENU = [move(j, k) for j in range(2) for k in range(4)]


@cache
def mass(r, histogram):
    # Laurent polynomial in exp(i phi), with exponents shifted by the depth.
    poly = [(1, 0)]
    for j, (u, v) in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1))):
        for _ in range((histogram >> (4*j)) & 15):
            new = [[0, 0] for _ in range(len(poly)+2)]
            for k, (x, y) in enumerate(poly):
                new[k][0] += u*x+v*y
                new[k][1] += u*y-v*x
                new[k+1][0] += 2*r*x
                new[k+1][1] += 2*r*y
                new[k+2][0] += u*x-v*y
                new[k+2][1] += u*y+v*x
            poly = new
    real, imag = poly[len(poly)//2]
    assert imag == 0 and real > 0
    return real


def best(r, b):
    @cache
    def leaf(left, right):
        return max(mass(r, left), mass(r, right))

    def fixed(schedule):
        states = [(0, 0)]
        for p, q, u, v in schedule:
            states = [(x+p, y+q) for x, y in states]+[(x+u, y+v) for x, y in states]
        return sum(leaf(x, y) for x, y in states)

    @cache
    def adaptive(d, x, y):
        if d == b:
            return leaf(x, y)
        return max(adaptive(d+1, x+p, y+q) + adaptive(d+1, x+u, y+v)
                   for p, q, u, v in (MENU if d else MENU[:1]))

    schedules = combinations_with_replacement(MENU, b-1)
    den = 2*(4*r)**b
    first = max(fixed((MENU[0],)+s) for s in schedules)
    second = adaptive(0, 0, 0)
    leaf.cache_clear()
    adaptive.cache_clear()
    return F(first, den), F(second, den)


def majority(r, b):
    p = b//2
    chance = F(1, 2)+F(1, 4*r*r)
    return sum(comb(p, i)*chance**i*(1-chance)**(p-i)*(1 if i*2 > p else F(1, 2))
               for i in range((p+1)//2, p+1))


def pairs(tests):
    rows = []
    for r in (1, 2, 4):
        prev = (F(1, 2),)*3
        any_gain = False
        for b in range(1, 9):
            scores = (majority(r, b), *best(r, b))
            paired, fixed, adapt = scores
            assert F(1, 2) <= paired <= fixed <= adapt < 1
            assert all(x <= y for x, y in zip(prev, scores))
            if b <= 2:
                assert paired == adapt
            if b == 3:
                tests["third", r] = scores == prev
            if b == 4 and r == 1:
                tests["fourth"] = adapt > fixed
            any_gain |= adapt > fixed
            rows.append((r, b, *scores))
            prev = scores
        tests["gain", r] = any_gain
        tests["eighth", r] = fixed > paired
    assert len(rows) == 24
    return rows


class Refine(Exception):
    pass


def series(x, scale, sine=False):
    assert 0 < x < 1
    term = total = x
    k = 1
    while True:
        if sine:
            term = -term*x*x/(2*k*(2*k+1))
        else:
            term = -term*x*x*(2*k-1)/(2*k+1)
        if abs(term)*scale < 1:
            lower, upper = sorted((total, total+term))
            return F(floor(lower*scale), scale), F(ceil(upper*scale), scale)
        total += term
        k += 1


def heights(scale):
    u, v = series(F(1, 5), scale)
    x, y = series(F(1, 239), scale)
    lo, hi = 16*u-4*y, 16*v-4*x
    root = isqrt(5*scale**2)
    a, b = F(root, scale), F(root+1, scale)
    w0, w1 = (3-b)/2, (3-a)/2
    m, nxt = 0, 1
    for j in range(1, 19):
        m, nxt = nxt, nxt+m
        if j >= 6:
            arg0 = F(floor(scale*lo*((a-1)/2)**j), scale)
            arg1 = F(ceil(scale*hi*((b-1)/2)**j), scale)
            s0 = series(arg0, scale, True)[0]
            s1 = series(arg1, scale, True)[1]
            assert 0 < s0 <= s1
            yield j, m, (lo*m*w0/s1)**2, (hi*m*w1/s0)**2


def rounded(low, high):
    k = ceil(low)
    if k < high:
        raise Refine
    assert k-1 < low <= high <= k
    return k


def blocks(scale):
    rows = []
    tests = {"hidden": False}
    last = 2
    for j, m, a, b in heights(scale):
        k = rounded(a, b)
        assert k > last
        if j >= 10:
            tests["scale", j] = 729*m**4 < 1000*k < 730*m**4
        if j >= 12:
            tests["ratio", j-1] = 685*last < 100*k < 686*last
        last = k
        base = rounded(4*a, 4*b)
        previous = None
        for i, size in enumerate([2]+[2**h for h in range(4, 53, 4)]+[k-1, k]):
            if size < k:
                low, high = 4*a*a/size, 4*b*b/size
                if low <= 4*b:
                    raise Refine
            else:
                low, high = 4*a, 4*b
            if i < 14 and previous is not None:
                if previous != (low, high) and previous[0] < high:
                    raise Refine
            previous = low, high
            q = rounded(low, high)
            lower = rounded(low/44, high/44)
            upper = rounded(low*2**20, high*2**20)
            assert 0 < lower <= q <= upper and q >= base
            if i == 14:
                tests["hidden"] |= q == base
            rows.append((j, m, size, k, base, q, lower, upper))
    assert len(rows) == 208
    return rows, tests


def results():
    tests = {}
    signs = pairs(tests)
    for bits in (192, 384, 768):
        try:
            table, more = blocks(1 << bits)
            tests.update(more)
            print("Forecast misses", [name for name, passed in tests.items() if not passed])
            return signs, table
        except Refine:
            print("394 refining above", bits, "bits")
    raise ArithmeticError("Comparison unresolved")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, fields, rows in zip(("pairs", "blocks"), HEADERS, results(), strict=True):
        with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(fields.split())
            out.writerows(rows)
        print("394", name, len(rows))
