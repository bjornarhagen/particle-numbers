"""435. Reconstruct every winning interval from exact linear systems."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, header):
    with (BASE/name).open(newline="") as stream:
        fields, *rows = csv.reader(stream)
    assert fields == header.split()
    assert all(len(row) == len(fields) for row in rows)
    return iter(rows)


def indices(mask):
    return [i+1 for i in range(mask.bit_length()) if mask & (1 << i)]


@lru_cache(maxsize=None)
def solve(mask):
    a = indices(mask)
    n = len(a)
    matrix = [[Q(l**(2*i+1)) for l in a]+[Q(i == 0)] for i in range(n)]
    for i in range(n):
        row = matrix[i]
        assert row[i]
        matrix[i] = [x/row[i] for x in row]
        for k in range(n):
            if k != i:
                factor = matrix[k][i]
                matrix[k] = [x-factor*y for x, y in zip(matrix[k], matrix[i])]
    weights = [row[-1] for row in matrix]
    assert all((-1)**i*x > 0 for i, x in enumerate(weights))
    for j in range(n+1):
        cost = sum(x*l**(2*j+1) for x, l in zip(weights, a))
        rhs = int(j == 0) if j < n else (-1)**(n+1)*prod(a)**2
        assert cost == rhs
    return weights


def lines(d, r):
    all_lines = {0: (Q(0), Q(0), Q(0), 0)}
    for mask in range(1, 1 << d):
        a = indices(mask)
        if len(a) not in (r, r+1):
            continue
        weights = solve(mask)
        p = abs(sum(x*l**(2*r+1) for l, x in zip(a, weights)))
        assert p.denominator == 1 and p == (prod(a)**2 if len(a) == r else 0)
        w = sum(map(abs, weights))
        # Height is intercept minus rate times x.
        all_lines[mask] = (1/w, p/w, w, int(p))
    assert len(all_lines) == 1+comb(d, r)+comb(d, r+1)
    assert len(all_lines) <= 463
    return all_lines


def intersection(b, m, pool):
    lo, hi = Q(0), None
    for top, rate, _, _ in pool.values():
        if m == rate:
            if top > b:
                return None
        elif m > rate:
            tight = (b-top)/(m-rate)
            if hi is None or tight < hi:
                hi = tight
        else:
            lo = max(lo, (top-b)/(rate-m))
        if hi is not None and hi < lo:
            return None
    return lo, hi


def winners(pool, x, height):
    hits = []
    for mask, (b, m, _, _) in pool.items():
        value = b-m*x
        assert value <= height
        if value == height:
            hits.append(mask)
    return hits


def labels(items):
    return " ".join(str(i) for i in items)


def pieces(pool):
    ranges = {}
    for mask, (b, m, _, _) in pool.items():
        assert m >= 0
        region = intersection(b, m, pool)
        if region is not None:
            ranges.setdefault(region, []).append(mask)
    ordered = sorted((a, b) for a, b in ranges if b != a)
    assert ordered[0][0] == 0 and ordered[-1][1] is None
    result = []
    for i, (x, end) in enumerate(ordered):
        group = ranges[x, end]
        base, rate = pool[group[0]][:2]
        y = base-rate*x
        assert y >= 0 and (rate == 0) == (end is None)
        if i:
            assert x == ordered[i-1][1] and result[-1][1] > y
            old_b, old_m = pool[result[-1][3][0]][:2]
            assert old_m > rate and old_b-old_m*x == y
        assert all(pool[k][:2] == (base, rate) for k in group)
        mid = x+1 if end is None else (x+end)/2
        assert winners(pool, mid, base-rate*mid) == group
        at = sorted(k for (a, b), ids in ranges.items() if a == x or b == x for k in ids)
        assert at == winners(pool, x, y)
        result.append((x, y, at, group))
    starts = {row[0] for row in result}
    assert all(a in starts and (b is None or b in starts) for a, b in ranges)
    return result


def edges(d, r, pool, data):
    h = sum(Q(1, i) for i in range(1, d+1))
    full = 2**d-1
    if r == d:
        assert len(data) == 2 and data[0][3] == [full] and data[0][1] == 1/h
        assert data[1] == (Q(1, factorial(d)**2), 0, [0, full], [0])
    if r == d-1:
        assert data[-1][3] == [full] and data[-1][1] == 1/h
        assert data[-2][3] == [full >> 1]
        assert data[-1][0] == d/(factorial(d)**2*h)
        for k in range(1, d+1):
            rem = full-2**(k-1)
            expected = [z*(1-Q(i*i, k*k)) for i, z in enumerate(solve(full), 1)
                        if i != k]
            assert solve(rem) == expected
            intercept, slope = pool[rem][:2]
            cut = (intercept-1/h)/slope
            assert cut <= data[-1][0] and (cut == data[-1][0]) == (k == d)
    if r == 1:
        assert len(data) == 2+d//2
        for j, (x, y, _, inside) in enumerate(data[:-1]):
            k = d-j
            assert inside == [2**(k-1)] and y == k-k**3*x
            if j:
                assert x*((k+1)**3-k**3) == 1
        g = d*d//4
        assert data[-1][:2] == (Q(1, d*d-g), Q(d*g, d*d-g))
        if d > 1:
            assert data[-1][3] == sorted({2**(d-1)+2**(k-1)
                                          for k in (d//2, (d+1)//2)})
        for mask in pool:
            if len(indices(mask)) == 2:
                i, k = indices(mask)
                assert pool[mask][2] == Q(k*k-i*k+i*i, i*k*(k-i))


    if d in (2, 3):
        known = {
            (2, 1): ([0, Q(1, 7), Q(1, 3)], [2, 1, 3]),
            (2, 2): ([0, Q(1, 4)], [3, 0]),
            (3, 1): ([0, Q(1, 19), Q(1, 7)], [4, 2, 5]),
            (3, 2): ([0, Q(2, 53), Q(1, 22)], [5, 3, 7]),
            (3, 3): ([0, Q(1, 36)], [7, 0]),
        }
        assert ([item[0] for item in data], [item[3][0] for item in data]) == known[d, r]
        if d == 3 and r == 2:
            assert data[0][2] == [5, 6] and data[0][3] == [5]
            assert pool[5][2:] == (Q(7, 6), 9) and pool[6][2:] == (Q(7, 6), 36)
    if r == 1 and d == 2:
        assert solve(2) == [Q(1, 2)] and solve(3) == [Q(4, 3), Q(-1, 6)]


def fields(x):
    return x.numerator, x.denominator


def replay(stages, frontiers, test, details):
    for d in range(1, 11):
        previous = Q(d)
        for r in range(1, d+1):
            key = d, r
            pool = lines(d, r)
            data = pieces(pool)
            edges(d, r, pool, data)
            test(key, "heights", previous == data[0][1] > data[-1][1])
            previous = data[-1][1]
            active, at_points = set(), set()
            for i, (x, y, at, inside) in enumerate(data, 1):
                active.update(inside)
                at_points.update(at)
                mask = min(inside)
                _, _, w, p = pool[mask]
                row = (d, r, i, *fields(x), *fields(y), mask, *fields(w), p,
                       labels(at), labels(inside))
                test((*key, i), "frontier", next(frontiers) == list(map(str, row)))
                if details:
                    print(*row)
            total = len(data)-1
            stage = (d, r, len(pool)-1, total, len(active-{0}), len(at_points-active-{0}),
                     *fields(data[0][1]), *fields(data[-1][1]), *fields(data[-1][0]))
            test(key, "stage", next(stages) == list(map(str, stage)))
            if details:
                print(*stage)


            test(key, "unique", all(len(x[3]) == 1 for x in data[:-1]), True)
            if total >= 2:
                chosen = [set(indices(min(t[3]))) for t in data[:-1]]
                ok = True
                for old, new in zip(chosen, chosen[1:]):
                    if len(old-new) != 1 or {k-1 for k in old-new} != new-old:
                        ok = False
                test(key, "one move", ok, True)
            if r < d:
                test(key, "drop largest", any(indices(m)[:-1] == indices(data[-2][3][0])
                                              for m in data[-1][3]), True)
            if r == 1:
                baseline = total
            if d >= 4 and r == 2:
                test(key, "more slopes", total > baseline, True)
        assert previous == 0
    assert next(stages, None) is None and next(frontiers, None) is None


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(key, label, valid, forecast=False):
        nonlocal hits
        if valid:
            hits += 1
        elif forecast:
            misses.append((key, label))
        else:
            unresolved.append((key, label))

    stages = read("stages.csv", "d r candidates slopes active touches startn startd "
                  "endn endd lastn lastd")
    frontiers = read("frontiers.csv", "d r part xn xd yn yd mask wn wd P at inside")
    replay(stages, frontiers, test, details)
    print("435 checked all 55 harmonic thresholds, open pieces and ties.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve check differences before using the affected results")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
