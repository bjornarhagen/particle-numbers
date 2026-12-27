"""401. Verify the elimination, grid tests and all signed gap representatives."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name, header, size):
    with (HERE/name).open("r", encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        rows = list(reader)
    assert len(rows) == size
    return iter(rows)


def term(i=0, j=0):
    return {(i, j): 1}


def add(*polys):
    result = {}
    for p in polys:
        for index, c in p.items():
            result[index] = result.get(index, 0)+c
    return {k: v for k, v in result.items() if v}


def mul(*polys):
    result = term()
    for p in polys:
        if isinstance(p, int):
            p = {(0, 0): p}
        result = add(*({(i+s, j+t): c*d}
                       for (i, j), c in result.items() for (s, t), d in p.items()))
    return result


def algebra():
    one, xy, inv = term(), term(1, 1), term(-1, -1)
    x, y = term(2, 0), term(0, 2)  # X and Y of the proof.
    r, rinv = term(1, -1), term(-1, 1)
    c = add(x, mul(-1, y))
    d = mul(inv, add(one, mul(-1, x), mul(-1, y)))
    h = add(x, mul(-1, c, add(x, y)))
    a = mul(r, add(one, mul(-1, c)))
    b = mul(rinv, add(one, c))
    assert a == add(mul(2, xy), mul(x, d))
    assert b == add(a, mul(-1, c, d))
    assert mul(a, b) == add(one, mul(-1, c, c))
    assert add(a, mul(c, r)) == r
    assert add(a, mul(c, rinv)) == add(r, mul(-1, c, c, inv))
    assert mul(xy, add(a, mul(-1, c, rinv))) == h
    assert mul(xy, add(a, mul(-1, c, r))) == mul(x, add(one, mul(-2, c))) == add(h, mul(-1, c, c))
    left = add(mul(c, c, add(one, mul(-1, x)), add(one, mul(-1, y))),
               mul(-1, h, add(x, y, mul(-2, x, y))))
    right = mul(y, add(y, mul(-1, add(mul(2, one), mul(-3, x)), y, y),
                       mul(-1, x, add(mul(3, one), mul(-4, x), mul(x, x), mul(2, x, y)))))
    assert left == right
    for u in [50, 385]:
        assert 24*u*10**6-68*u*u*1000+48*u**3 > 10**9
        assert 288*u < 136000
    assert 620**2 < 385000 < 500000 and 224**2 > 50000
    assert 708**2 > 500000 and 224+708 < 1000


def structure():
    required = set(range(1, 46)).difference([17, 22, 38]) | {51}

    def offsets(row):
        return sorted(j-row for j in range(39) if abs(j-row) not in required)

    for i in range(7):
        assert offsets(i) == [0, 17, 22] + ([38] if i == 0 else [])
        assert offsets(i+17) == ([-17, 0, 17] if i < 5 else [-22, -17, 0])
        assert offsets(i+22) == [-22, -17, 0]
        assert offsets(i+39) == [-38, -22, -17]
    for gap, needed in [(22, {0, 16, 22, 38}), (17, {0, 4, 17, 21, 34, 38})]:
        supp = {j for j in range(39) if j % gap in (0, 38 % gap)}
        assert supp == needed
    assert {44-j for j in (0, 16, 38)} <= required
    assert {47-j for j in (4, 17, 21, 34, 38)} <= required
    assert {51-j for j in (0, 4, 17, 21, 38)} <= required | {47}
    blocks = (17, 34, 22, 44, 38)
    assert [j for j in blocks if j not in required] == [17, 22, 38]
    assert [(i, j) for i, j in combinations(blocks, 2) if abs(i-j) not in required] == [
        (17, 34), (22, 44)]


def verify_paths(details):
    stored = read("paths.csv", "unit start stop edge opposite pivot product", 23)
    cycle = [17*i % 39 for i in range(39)]
    route = [0]+list(reversed(cycle[cycle.index(38):]))
    assert route[-1] == 38 and len(route) == len(set(route)) == 24
    assert all(abs(i-j) in (17, 22) for i, j in zip(route, route[1:]))
    assert all(abs(i-j) != 44 for i, j in zip(route, route[2:]))
    assert 1-Q(1, 20)/Q(2, 5) == Q(7, 8)
    assert 1-Q(1, 2)/Q(7, 8) > Q(2, 5)
    for unit, step, target, floor in ((38, -1, (3, 4), Q(37, 1000)), (0, 1, (9, 9), Q(1, 2500))):
        k = route.index(1)
        x = high = 0
        for n, j in enumerate(range(route.index(unit)+step, k+step, step), 1):
            u, v = route[j-step], route[j]
            cross, other = abs(u-v), abs(v-route[j+step])
            x += cross == 17
            high += other == 17
            assert cross == 17 or other == 17
            pivot = Q(7, 8) if other == 17 else Q(2, 5)
            total = Q(7, 8)**high * Q(2, 5)**(n-high)
            assert next(stored) == list(map(str, (unit, u, v, cross, other, pivot, total)))
        assert (x, high) == target and n == (7 if unit == 38 else 16)
        assert total > floor
    assert Q(708**3, 1000**3)*1000/(20*37)+Q(2500, 8*20**4) < Q(1, 2)
    if details:
        print("401 path", *route)


def exponent(q, gaps, c):
    if not q:
        return 0, 0, 0, 0
    modes = {(n-1)//2 % q for n in c}
    lifts = {}
    for r in range(1, q):
        lift = range(r-q*(max(gaps)//q+1), max(gaps)+1, q)
        lifts[r] = [k for k in lift if abs(k) in gaps]
    weak = [r for r, ks in lifts.items() if len(ks) < 2]
    den = 2 if not weak else 0
    if (q == 38 and weak == [17, 21] and lifts[17] == [-21] and lifts[21] == [21]
            and {42, 4, 34} <= gaps and len(c) == len(modes)):
        neighbors = [-42, -4, 34]
        assert all(k in lifts[34] for k in neighbors)
        u, v, w = neighbors
        assert w-v == v-u == q
        assert (u*u-2*v*v+w*w)//(2*q) == q
        assert [r for r in weak if (34-r) % q in weak] == [17]
        for direction in (1, -1):
            residue = (17*direction) % q
            k, = lifts[residue]
            assert Q(21*direction, 2)+Q(k, q)*Q(q, 2) == 0
        den = 4
    if q == 22 and 29 not in gaps:
        den = 0
    return len(modes), len(weak), len(lifts[17]), den


def labels():
    prime = set(range(2, 392))
    for j in range(2, 20):
        prime.difference_update(range(j*j, 392, j))
    keep = {v for v in range(103, 392) if all(v % d for d in [2, 3, 5, 7])}
    for n in range(127, 130):
        choices = set(range(n, 2*n)) & keep
        for remove in [0]+sorted(choices):
            counts = choices-{remove}
            yield 0, n, remove, counts & prime, counts-prime
    second = choices.difference([163, 197, 221, 239, 247]).union([103, 391])
    for code, counts in enumerate([choices-{229, 137}, second, second | {281}], 1):
        assert counts <= keep
        yield code, (129 if code == 1 else 0), 0, counts & prime, counts-prime


def certify(p, c, gaps):
    def clear(t):
        return {(i-1)//2 % t for i in p}.isdisjoint({(j-1)//2 % t for j in c})

    absent = sorted(set(range(1, max(gaps)+2))-gaps)
    compact = all(j == 17 or j > 21 for j in absent) and 34 in gaps
    extended = all(j > 45 or j in (17, 22, 38) for j in absent) and 51 in gaps
    q = 0
    if compact and clear(22):
        q = 22
    if extended and clear(38):
        assert not q
        q = 38
    m = absent[0]
    basic = m if clear(m) else m+1
    lower = max([basic]+([22] if compact else [])+([38] if extended else []))
    first = next(i for i in range(1, max(gaps)+2) if clear(i))
    assert first >= lower
    return q, first if first == lower else 0


def designs(details):
    stored = read("designs.csv",
                  "control N removed low high primes composites gaps max_gap q residues weak "
                  "signed17 pairs55 prime55 composite55 denominator", 83)
    original, selected, checks = {}, [], {}
    classes = []
    for case, n, rem, p, c in labels():
        assert p and c and p.isdisjoint(c)
        lo, hi = min(p | c), max(p | c)
        bound = (hi-lo)//2
        by_offset = {j: p.intersection({v+2*j for v in c}) for j in range(-bound, bound+1)}
        gaps = {abs(j) for j in by_offset if by_offset[j]}
        pairs = [(i, i-2*j) for j in [-55, 55] for i in by_offset.get(j, ())]
        q, exact = certify(p, c, gaps)
        if not case:
            original[n, rem] = gaps
            assert q == exact
            if not q:
                assert rem
                continue
            selected.append(q)
            if q == 22:
                assert 29 in gaps
        else:
            checks["grid", case] = q == 38
            if case > 1:
                assert 137 in p and (lo, hi) == (103, 391)
                if q == 38:
                    assert gaps.isdisjoint([38, 76, 114])
        residues, weak, signed17, denom = exponent(q, gaps, c)
        unique_pair = pairs[0] if len(pairs) == 1 else (0, 0)
        result = (case, n, rem, lo, hi, len(p), len(c), len(gaps), max(gaps),
                  q, residues, weak, signed17, len(pairs), *unique_pair, denom)
        assert next(stored) == list(map(str, result))
        classes.append(denom)
        if case:
            checks["exponent", case] = denom == [4, 4, 2][case-1]
            if case == 1:
                checks["double"] = original[129, 137] == gaps
            elif case == 2:
                checks["without 281"] = not pairs
            else:
                checks["with 281"] = pairs == [(281, 391)]
        elif rem:
            checks[n, rem] = denom == (4 if (n, rem) == (129, 137) else 2)
        else:
            assert q == (38 if n > 128 else 22) and not weak
            if n == 129:
                checks["original pair"] = pairs == [(137, 247)]
        if details and (case or not rem or denom != 2):
            print("401", *result)
    assert len(original) == 95 and len(classes) == 83
    assert selected.count(22) == 59 and selected.count(38) == 21
    checks["229"] = original[129, 229] == original[129, 0]
    checks["only 55"] = original[129, 0]-{55} == original[129, 137]
    print("401 verified 23 path edges and 83 promises")
    print("Forecast misses", [key for key, ok in checks.items() if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    opts = parser.parse_args()
    algebra()
    structure()
    verify_paths(opts.details)
    designs(opts.details)
