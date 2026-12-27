"""404. Bound every four-look branch and choose the last direction."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
HEADERS = (
    "L i j lo point hi cell paired_hi",
    "p q winner runner lo hi runner_lo runner_hi",
)
CASES = ((0, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1))
S = 10**12


def bound(base, square=0):
    """Outward integers at scale S for base + sqrt(square)."""
    d = base.denominator
    m = S*base.numerator
    a, b = (S*d)**2*square.numerator, square.denominator
    low = (m+isqrt(a//b))//d
    assert (low*d-m <= 0 or (low*d-m)**2*b <= a)
    assert (low+1)*d > m and ((low+1)*d-m)**2*b > a
    return low, low+int((low*d-m)**2*b != a or low*d < m)


def functions(a):
    if 6*a <= 1:
        zero = bound((3+4*a)/8)
        plus = bound(F(7, 16)+3*a/4)
    else:
        zero = bound(0, a+(1+4*a)**2/64)
        plus = bound(F(5, 16)+3*a/4+a/(1+2*a))
    return zero, plus, bound(-F(1, 16)-a/4, a)


def enclosure(case, low, high):
    if case == (0, 0):
        assert 16*low**2 <= 41*S*S <= 16*high**2
    elif case == (0, -1):
        assert 8*low <= 11*S <= 8*high
    elif case == (-1, -1):
        assert (8*low+3*S)**2 <= 128*S*S <= (8*high+3*S)**2
    else:
        assert low < S*{(0, 1): F(9, 5), (1, 1): 2, (1, -1): F(8, 5)}[case]


def branches(tests):
    rows, old = [], {}
    for p in range(10):
        L = 6 << p
        table = [functions(F(n, L)) for n in range(L+1)]
        best = {}
        for i, j in CASES:
            points = [table[n][i][0]+table[L-n][j][0] for n in range(L+1)]
            cells = [table[n+1][i][1]+table[L-n][j][1] for n in range(L)]
            low, high = max(points), max(cells)
            last = old.get((i, j), (0, 0, 4*S, 0))
            assert last[0] <= low <= high <= last[2]
            enclosure((i, j), low, high)
            best[i, j] = low, points.index(low), high, cells.index(high)
        mixed = {}
        for i, j in CASES:
            neg = (-i, -j) if (-i, -j) in best else (-j, -i)
            total = best[i, j][2]+best[neg][2]
            rows.append((L, i, j, *best[i, j], total))
            if i or j:
                mixed[i, j] = total
        old = best
        if L == 48:
            tests["separation"] = 5*max(mixed.values()) < 16*S
    assert L == 3072 and 5*max(mixed.values()) < 16*S
    tests["closest"] = {k for k, v in mixed.items() if v == max(mixed.values())} == {
        (0, 1), (0, -1)}
    assert len(rows) == 60
    return rows


def square(j, q):
    # (2J-1)^2 = (x+y sqrt(2))/z.
    return 32*q*q+9*j*j, 24*q*j, 64*(q*q+j*j)


def compare(first, second):
    a, b, c = first
    d, e, f = second
    x, y = a*f-c*d, b*f-c*e
    if not x or not y or x*y > 0:
        return (x+y > 0)-(x+y < 0)
    return (1 if x > 0 else -1)*(1 if x*x > 2*y*y else -1)


def rounded(score):
    lo, hi = S//2, S
    while hi-lo > 1:
        m = (lo+hi)//2
        if compare(score, ((2*m-S)**2, 0, S*S)) >= 0:
            lo = m
        else:
            hi = m
    return lo, hi if compare(score, ((2*lo-S)**2, 0, S*S)) else lo


def angles(tests):
    rows, ninety, close = [], [], []
    target = bound(F(1, 2), F(41, 256))
    last = (0, 0, 1)
    for p in range(13):
        q = 1 << p
        top = []
        for j in range(q+1):
            value = square(j, q)
            pos = 0
            while pos < len(top) and compare(value, top[pos][1]) <= 0:
                pos += 1
            top.insert(pos, (j, value))
            del top[2:]
        (j, win), (k, second) = top
        assert compare(win, (41, 0, 64)) < 0 and compare(win, last) >= 0
        last = win
        low, high = rounded(win)
        rows.append((p, q, j, k, low, high, *rounded(second)))
        if compare(win, (16, 0, 25)) > 0:
            ninety.append(p)
        if (target[1]-low)*10**6 < S:
            close.append(p)
        else:
            assert (target[0]-high)*10**6 >= S
        tests["nearest", p] = ((j == 0 or (8*j-4)**2 < 18*q*q)
                               and (8*j+4)**2 > 18*q*q)
    tests["half"] = ninety[:1] == [1] and all(2*r[2] == r[1] for r in rows[1:5])
    tests["millionth"] = close[:1] == [5]
    assert len(rows) == 13
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests = {}
    data = branches(tests), angles(tests)
    for name, header, values in zip(("branches", "angles"), HEADERS, data, strict=True):
        with (BASE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(values)
        print("404", name, len(values))
    print("Forecast misses", [name for name, ok in tests.items() if not ok])
