"""370. Independently find all recurring records and check the saved windows."""
import argparse
import csv
from fractions import Fraction
from functools import cmp_to_key
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SEEDS = {1: (5, 2), 2: (3, 1), 3: (4, 1), 4: (5, 1), 8: (33, 4)}
STEPS = {1: (9, 4), 2: (3, 1), 3: (649, 180), 4: (9, 2), 8: (33, 4)}
ONE = (1, 0)


class Uncertain(Exception):
    """An interval still straddles a cutoff."""


def scale(x, k):
    return x[0]*k, x[1]*k


def multiply(x, y, d):
    return x[0]*y[0]+d*x[1]*y[1], x[1]*y[0]+x[0]*y[1]


def compare(x, y, d):
    a, b = x[0]-y[0], x[1]-y[1]
    if not b:
        return (a > 0)-(a < 0)
    if b < 0:
        return -compare(y, x, d)
    return 1 if a >= 0 or d*b*b > a*a else -1


def norm(x, d):
    return x[0]**2-d*x[1]**2


def gap(x, d):
    return abs(norm(x, d)-4)


def bisect_root(radicand, a, b):
    target = radicand*S*S
    while b-a > 1:
        mid = (a+b)//2
        if mid*mid < target:
            a = mid
        else:
            b = mid
    assert a*a < target < b*b
    return a


def reduced(h, d, unit, g):
    k, n = SEEDS[h]
    target = d*n*n+4
    assert (isqrt(4*target)+1)//2 == k and abs(target-k*k) == g
    u, v = unit
    assert u*u-1 == d*v*v and u <= 649 and v > 0
    low, high = g*u, 2*g*u
    while high-low > 1:
        mid = (low+high)//2
        if (mid-g*u)**2 < g*g*d*v*v:
            low = mid
        else:
            high = mid
    q = low
    assert compare((q, 0), scale(unit, g), d) < 0
    assert compare((q+1, 0), scale(unit, g), d) > 0
    floor_B = 8*q*(q+4)+2*k
    assert floor_B > max(q+4, 8*q)
    assert floor_B**2 > max(2*(q+4), 16*q*q*(q+4))
    assert (2*u)**3*(floor_B+2*n*(h+2)) < (2*4**64+1)*h
    limit = (2*u+q+4)//(2*h)
    for c in range(4-q, 5+q):
        if c == 4:
            continue
        for N in range(-limit, limit+1):
            square = d*N*N+c
            if square < 0:
                continue
            root = isqrt(square)
            if root*root != square:
                continue
            for K in ((-root, root) if root else (0,)):
                pair = K, N
                if compare(pair, ONE, d) >= 0 and compare(pair, unit, d) < 0:
                    yield pair


def select(items, unit, d):
    def order(x, y):
        test = compare(scale(y, gap(x, d)), scale(x, gap(y, d)), d)
        return test or compare(x, y, d)
    by_score = sorted(items, key=cmp_to_key(order))
    best = by_score[0]
    kept = []
    for x in by_score:
        left = scale(best, gap(x, d))
        right = scale(multiply(unit, x, d), gap(best, d))
        if compare(left, right, d) >= 0:
            break
        if not kept or compare(x, kept[-1], d) < 0:
            kept.append(x)
    assert kept and kept[0] == best
    return kept[::-1]


def descending(kept, unit, d):
    inverse = unit[0], -unit[1]
    points = kept
    while points[-1][1] <= 4**4096:
        points = [multiply(unit, x, d) for x in points]
    i = len(points)-1
    for j in range(4096, 63, -1):
        m = 4**j
        while points[i][1] > m:
            i -= 1
            if i < 0:
                points = [multiply(inverse, x, d) for x in points]
                i = len(points)-1
        x = points[i]
        y = points[i+1] if i+1 < len(points) else multiply(unit, points[0], d)
        assert x[0] > 0 and 0 < x[1] <= m < y[1]
        assert norm(x, d) == norm(kept[i], d)
        yield j, i


def extrapolate(kept, unit, d, m):
    edge = 0, 2*m+1
    answer = (0, 0)
    for x in kept:
        while compare(x, edge, d) >= 0:
            x = multiply(x, (unit[0], -unit[1]), d)
        while compare(multiply(x, unit, d), edge, d) < 0:
            x = multiply(x, unit, d)
        if compare(x, answer, d) > 0:
            answer = x
    return answer


def closest(pairs, d):
    low, high = S, S
    winner = None
    for k, n in pairs:
        target = d*n*n+4
        g = abs(k*k-target)
        # k+L(n) is strictly less than 2k+1/2.
        if not g or 2*g*S >= (4*k+1)*high:
            continue
        lower = bisect_root(target, k*S-S//2, k*S+S//2)
        left = g*S*S//(k*S+lower+1)
        right = -((-g*S*S)//(k*S+lower))
        if right < low:
            low, high, winner = left, right, (k, n)
        elif left <= high:
            raise Uncertain("two distances")
    assert winner is not None
    return winner


def brute(d, m):
    pairs = (((isqrt(4*(d*n*n+4))+1)//2, n) for n in range(1, m+1))
    return closest(pairs, d)


def intermediate(items, unit, d, m):
    # Work backwards from the first positive pair with n above the range.
    pairs = []
    for x in items:
        while x[0] <= 0 or x[1] <= m:
            x = multiply(x, unit, d)
        k, n = multiply(x, (unit[0], -unit[1]), d)
        if k > 0 and 0 < n <= m and k == (isqrt(4*(d*n*n+4))+1)//2:
            pairs.append((k, n))
    return closest(pairs, d)


def series(n, den):
    # log(n/den) as a sum in powers of 1-den/n.
    assert den <= n <= 2*den
    u = n-den
    a = b = S
    low = high = 0
    for j in range(1, PRECISION+1):
        a = a*u//n
        b = -((-b*u)//n)
        low += a//j
        high -= (-b)//j
    high -= (-2*b*u)//(n*(PRECISION+1))
    return low, high


def log_value(x, root):
    bounds = sorted(x[0]*S+x[1]*r for r in (root, root+1))
    values = []
    for side, n in enumerate(bounds):
        if n < S:
            raise Uncertain("coordinate")
        den = S
        val = 0
        while n > 2*den:
            den *= 2
            val += TWO[side]
        values.append(val+series(n, den)[side])
    return values


def fraction(length, total, actual, key, reports):
    a = Fraction(length[0], total[1])
    b = Fraction(length[1], total[0])
    if a <= 0:
        raise Uncertain("positive weight")
    p = Fraction(actual, 4033)
    tolerance = Fraction(1, 100)
    if a-p > tolerance or p-b > tolerance:
        reports[key] = False
    elif max(b-p, p-a) < tolerance:
        reports[key] = True
    else:
        raise Uncertain("frequency")
    rounded = round(a*10**9)
    if not 2*rounded-1 < 2*10**9*a <= 2*10**9*b < 2*rounded+1:
        raise Uncertain("rounded weight")
    return rounded


def floor_peak(x, y, d):
    numerator = scale(y, gap(x, d)*10**9)
    divisor = multiply((0, 2), x, d)
    left, right = 0, 1
    while compare(numerator, scale(divisor, right), d) >= 0:
        left, right = right, 2*right
    while right-left > 1:
        mid = (left+right)//2
        if compare(numerator, scale(divisor, mid), d) >= 0:
            left = mid
        else:
            right = mid
    return left


def first_break(small, indices, items, kept, unit, d):
    j = 9
    while True:
        if j == 9:
            x = small
        elif j < 64:
            x = intermediate(items, unit, d, 4**j)
        elif j <= 4096:
            x = kept[indices[j]]
        else:
            x = extrapolate(kept, unit, d, 4**j)
        actual = gap(x, d)
        if actual != (23, 9, 5)[(j-3) % 3]:
            return j, actual
        j += 1


def compute():
    cycles, windows, reports, products = [], [], {}, {}
    for h, unit in STEPS.items():
        d = h*h+4
        g = 3 if h in (2, 8) else 1
        root = bisect_root(d, h*S, (h+2)*S)
        items = list(reduced(h, d, unit, g))
        assert len(set(items)) == len(items) and min(gap(x, d) for x in items) == g
        kept = select(items, unit, d)
        sizes = {gap(x, d) for x in kept}
        assert g in sizes
        reports["gap diversity", h] = len(sizes) > 1
        indices = dict(descending(kept, unit, d))
        assert len(indices) == 4033
        total = log_value(unit, root)
        logs = [log_value(x, root) for x in kept]
        logs.append(log_value(multiply(kept[0], unit, d), root))
        low = high = wins = 0
        numerator = denominator = top = bottom = ONE
        rows, large, small = [], False, True
        for i, x in enumerate(kept):
            y = kept[i+1] if i+1 < len(kept) else multiply(kept[0], unit, d)
            assert compare(y, x, d) > 0
            top = multiply(top, y, d)
            bottom = multiply(bottom, x, d)
            lo = logs[i+1][0]-logs[i][1]
            hi = logs[i+1][1]-logs[i][0]
            count = sum(index == i for index in indices.values())
            if gap(x, d) == g:
                low += lo
                high += hi
                wins += count
                numerator = multiply(numerator, y, d)
                denominator = multiply(denominator, x, d)
            value = scale(y, gap(x, d))
            cutoff = multiply((0, 3), x, d)
            large |= compare(value, cutoff, d) > 0
            small &= compare(value, scale(cutoff, 2), d) < 0
            peak = floor_peak(x, y, d)
            weight = fraction((lo, hi), total, count, ("observed share", h, i+1), reports)
            rows.append([h, i+1, len(items), len(kept), *x, norm(x, d),
                         gap(x, d), *y, peak, weight, count])
        assert top == multiply(unit, bottom, d)
        assert sum(row[-1] for row in rows) == 4033
        reports["upper limit", h] = large and small
        share = fraction((low, high), total, wins, ("observed share", h, "g"), reports)
        cycles.extend(row[:-1]+[share, row[-1]] for row in rows)
        products[h] = numerator, denominator
        a = multiply(numerator, numerator, d)
        b = multiply(denominator, denominator, d)
        if h in (1, 2, 4):
            reports["above half", h] = compare(a, multiply(unit, b, d), d) > 0
        if h == 8:
            left = multiply(a, numerator, d)
            right = multiply(multiply(unit, b, d), denominator, d)
            reports["below third", h] = compare(left, right, d) < 0
        for j in range(3, 10):
            m = 4**j
            actual = brute(d, m)
            projected = extrapolate(kept, unit, d, m)
            reports["early cycle", h, j] = actual == projected
            windows.append([h, j, m, actual[1], actual[0], gap(actual, d),
                            projected[1], projected[0], gap(projected, d), int(actual == projected)])
        if h == 8:
            broken = first_break(actual, indices, items, kept, unit, d)
            reports["first break", broken[0]] = broken[0] == 9
    a, b = products[1]
    c, e = ((x, 2*y) for x, y in products[4])
    reports["equal weights", 1, 4] = multiply(a, e, 5) == multiply(b, c, 5)
    assert len(windows) == 35
    return cycles, windows, reports, broken


def check(name, fields, expected):
    with (BASE / name).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == fields.split(), name
        rows = list(reader)
    assert len(rows) == len(expected), name
    for i, row in enumerate(expected):
        assert list(map(str, row)) == rows[i], (name, i+1)


def main(details):
    global PRECISION, S, TWO
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for PRECISION in (176, 352, 704):
        S = 2**PRECISION
        TWO = series(2, 1)
        try:
            cycles, windows, reports, broken = compute()
            break
        except Uncertain as why:
            print("unresolved at", PRECISION, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons.")
    check("cycles.csv", "h index candidates kept K N c gap next_K next_N peak weight W wins",
          cycles)
    check("windows.csv", "h j M n k gap cycle_n cycle_k cycle_gap match", windows)
    if details:
        for h in STEPS:
            rows = [row for row in cycles if row[0] == h]
            print("h", h, "recurring gaps", *(row[7] for row in rows))
            print("largest peak and minimum gap weight in billionths",
                  max(row[10] for row in rows), rows[0][12])
    print("370 checked", len(cycles), "recurring records and 35 windows at", PRECISION, "bits")
    print("first break at h=8, j", broken[0], "gap", broken[1])
    print(len(reports)-sum(reports.values()), "missed forecasts")
    for key, ok in reports.items():
        if not ok:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
