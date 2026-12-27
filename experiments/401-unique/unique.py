"""401. Exact 38-site design checks and stability exponents for screened lists."""
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
HEADERS = (
    "unit start stop edge opposite pivot product",
    "control N removed low high primes composites gaps max_gap q residues weak signed17 "
    "pairs55 prime55 composite55 denominator",
)
NEED22 = (set(range(1, 22))-{17}) | {34}
NEED38 = (set(range(1, 46))-{17, 22, 38}) | {51}


def identities():
    for x, y in product(map(F, range(1, 14)), repeat=2):
        X, Y = x*x, y*y
        c, r, d = X-Y, x/y, (1-X-Y)/(x*y)
        a, b, h = r*(1-c), (1+c)/r, X-c*(X+Y)
        assert a == 2*x*y+X*d
        assert b == a-c*d and a*b+c*c == 1
        assert a+c*r == r and a+c/r == r-c*c/(x*y)
        assert x*y*(a-c*r) == X*(1-2*c) == h-c*c
        assert x*y*(a-c/r) == h
        assert c*c*(1-X)*(1-Y)-h*(X+Y-2*X*Y) == (
            Y*(Y-(2-3*X)*Y**2-X*(3-4*X+X**2+2*X*Y)))
    assert F(".62")**2 < F(".385")
    for u in (F(".05"), F(".385")):
        assert 4*u*(2-3*u)*(3-4*u) > 1 and 288*u-136 < 0
    assert 3-4*F(".385") > 1 and F(".224")**2 > F(".05")
    assert F(".708")**2 > F(1, 2) and F(".224")+F(".708") < 1


def patterns():
    def row(index, support=range(39), extra=()):
        return {j for j in support if abs(index-j) not in NEED38.union(extra)}

    for i in range(7):
        assert row(i) == {i, i+17, i+22} | ({38} if not i else set())
        assert row(i+17) == {i+17, i, i+34 if i <= 4 else i-5}
        assert row(i+22) == {i+22, i, i+5}
        assert row(i+39) == {i+1, i+17, i+22}
    for gap, expected in [(22, {0, 16, 22, 38}), (17, {0, 4, 17, 21, 34, 38})]:
        active = {0, 38}
        while True:
            more = {j for i in active for j in range(39) if abs(i-j) == gap}
            if more <= active:
                break
            active |= more
        assert active == expected
        if gap == 22:
            assert row(44, active, [17]) == {22}
            assert row(22, active-{22}, [17]) == {0}
        else:
            assert row(47, active, [22]) == {0}
            assert row(51, active, [22, 47]) == {34}
            assert row(34, active-{34}, [22]) == {17}
            assert row(17, active-{17, 34}, [22]) == {0}
    nodes = [0, 17, 22, 34, 38, 44]
    assert {(i, j) for i, j in combinations(nodes, 2) if j-i not in NEED38} == {
        (0, 17), (0, 22), (0, 38), (17, 34), (22, 44)}


def paths():
    identities()
    patterns()
    route = [0, 22]
    while route[-1] != 38:
        prior, now = route[-2:]
        new, = [j for j in range(39) if j != prior and abs(j-now) in (17, 22)]
        assert new not in route
        route.append(new)
    assert len(route) == 24 and route.index(1) == 16
    pivots = {17: F(".875"), 22: F(".4")}
    assert 1-F(".05")/pivots[22] == pivots[17]
    assert 1-F(".5")/pivots[17] > pivots[22]
    rows = []
    for start, walk, counts, lower in [
        (38, route[::-1], (3, 4, 4, 3), F(".037")),
        (0, route, (9, 7, 9, 7), F(".0004")),
    ]:
        edges, bounds = [], []
        total = F(1)
        for u, v, w in zip(walk, walk[1:], walk[2:]):
            edge, other = abs(u-v), abs(v-w)
            assert edge != 22 or other == 17
            edges.append(edge)
            bounds.append(other)
            total *= pivots[other]
            rows.append((start, u, v, edge, other, pivots[other], total))
            if v == 1:
                break
        assert tuple(seq.count(k) for seq in (edges, bounds) for k in (17, 22)) == counts
        assert total > lower
    assert F(".05")*F(".708")**3/F(".037")+F(".05")**4*F(".5")**3/F(".0004") < F(".5")
    assert len(rows) == 23
    return rows


def stability(q, gaps, composites):
    if q == 0:
        return 0, 0, 0, 0
    signed = gaps | {-k for k in gaps}
    parts = [set() for _ in range(q)]
    for k in signed:
        parts[k % q].add(k)
    assert not parts[0]
    weak = {r for r in range(1, q) if len(parts[r]) < 2}
    occupied = len({(n-1)//2 % q for n in composites})
    denom = 0
    if not weak:
        denom = 2
    elif (q == 38 and weak == {17, 21} and parts[17] == {-21}
          and parts[21] == {21} and {-42, -4, 34} <= parts[34]
          and occupied == len(composites)):
        weights = [(-42, 1), (-4, -2), (34, 1)]
        assert [sum(a*k**i for k, a in weights) for i in range(3)] == [0, 0, 2*q*q]
        assert [(i, j) for i in weak for j in weak if (i+j) % q == 34] == [(17, 17)]
        for k in signed:
            # Coefficients of 2/i times the two linear terms for unit tau.
            factor = int(k % q == 17)-int(k % q == 21)
            assert 21*factor+k*abs(factor) == 0
        denom = 4
    if q == 22 and 29 not in gaps:
        denom = 0
    return occupied, len(weak), len(parts[17]), denom


def screen(n):
    return all(n % p for p in (2, 3, 5, 7))


def design(control, n, remove, pool):
    assert all(map(screen, pool))
    primes = {p for p in pool if all(p % k for k in range(2, isqrt(p)+1))}
    composites = pool-primes
    assert primes and composites
    gaps = set()
    pairs = []
    for p, c in product(primes, composites):
        k = abs(p-c)//2
        gaps.add(k)
        if k == 55:
            pairs.append((p, c))
    pi, ci = pairs[0] if len(pairs) == 1 else (0, 0)

    def works(size):
        return not gaps.intersection(range(size, max(gaps)+1, size))

    q = 0
    for size, test in ((22, NEED22), (38, NEED38)):
        if test <= gaps and works(size):
            assert not q
            q = size
    if not control:
        m = next(k for k in range(1, max(gaps)+2) if k not in gaps)
        lower = max(m+int(not works(m)), 22*int(NEED22 <= gaps), 38*int(NEED38 <= gaps))
        grid = next(k for k in range(1, max(gaps)+2) if works(k))
        assert lower <= grid
        assert q == (grid if lower == grid else 0)
        if not q:
            return None, gaps
        if q == 22:
            assert 29 in gaps
    occupied, weak, signed17, denom = stability(q, gaps, composites)
    row = (control, n, remove, min(pool), max(pool), len(primes), len(composites),
           len(gaps), max(gaps), q, occupied, weak, signed17, len(pairs), pi, ci, denom)
    return row, gaps


def designs():
    rows, known, tests = [], {}, {}
    for n in (127, 128, 129):
        pool = {k for k in range(n, 2*n) if screen(k)}
        for remove in [0]+sorted(pool):
            row, gaps = design(0, n, remove, pool-{remove})
            known[n, remove] = gaps
            if row is None:
                assert remove
                continue
            rows.append(row)
            if not remove:
                assert row[9] == (38 if n == 129 else 22) and row[11] == 0
                if n == 129:
                    tests["original pair"] = row[13:16] == (1, 137, 247)
            else:
                tests[n, remove] = row[-1] == (4 if n == 129 and remove == 137 else 2)
    assert len(known) == 95
    assert [sum(row[9] == size for row in rows) for size in (22, 38)] == [59, 21]
    tests["only 55"] = known[129, 137] == known[129, 0]-{55}
    tests["229"] = known[129, 229] == known[129, 0]
    changed = pool-{163, 197, 221, 239, 247} | {103, 391}
    for tag, members in enumerate((pool-{137, 229}, changed, changed | {281}), 1):
        row, gaps = design(tag, 129 if tag == 1 else 0, 0, members)
        rows.append(row)
        tests["grid", tag] = row[9] == 38
        tests["exponent", tag] = row[-1] == (2 if tag == 3 else 4)
        if tag == 1:
            tests["double"] = gaps == known[129, 137]
        elif tag == 2:
            tests["without 281"] = row[13] == 0
        else:
            tests["with 281"] = row[13:16] == (1, 281, 391)
    assert len(rows) == 83
    print("401 exponents", {d: sum(x[-1] == d for x in rows) for d in (0, 2, 4)})
    print("Forecast misses", [name for name, ok in tests.items() if not ok])
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, header, values in zip(("paths", "designs"), HEADERS, (paths(), designs()), strict=True):
        with (BASE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(values)
        print("401", name, len(values))
