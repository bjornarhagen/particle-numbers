"""398. Independent checks of the path, arithmetic identities and residue collisions."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def data(file, fields, n):
    with (ROOT/file).open("r", encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        rows = list(reader)
    assert len(rows) == n
    return iter(rows)


def polynomial_checks():
    # Unisolvent substitution grid after multiplication by xy.
    axis = [Q(k) for k in range(1, 14)]
    for x, y, z in product(axis, axis, axis[:3]):
        r = x/y
        c = x**2-y**2
        d = (1-x**2-y**2)/(x*y)
        a = r*(1-c)
        b = (1+c)/r
        e = x*(x+y)
        assert a == 2*x*y+x**2*d
        assert b == a-c*d
        assert a*b == 1-c**2
        assert (z+c*r)*(z-c/r)-a*b == z**2+z*c**2/(x*y)-1
        left = e*((1-c)*d-c*r)-a**2/r
        right = 1-2*x*(x+y)+y*(x+y)*c-r*c**2
        assert left == right
        assert x*y*(1-right) == x**2*c**2+x*y*(2*x-y*c)*(x+y)


def numerical():
    # Use thousandths throughout.
    a, b, h = 620, 708, 1000
    assert 2*a*a < h*h < 2*b*b
    assert h**4-3*h*h*a*a+a**4 < 0
    assert h-b == 292 and b*(h-b) > 206*h
    assert 2*b-h == 416 and 416**2 < 174*h
    assert 292**2*174*416 + 2*292*206*h*416 + 206*500*h*174 > h*h*174*416
    assert h*h > 2*a*(a+186)
    assert a-186 == 434 and a+186 == 806 and 434**2*806 < 152*h*h
    assert 400*a**6 < 27*h**6
    assert h*h//2-600**2 == 140000 and h*h//2-a*a == 115600
    assert (h*h-500**2)*152 < 140000*900
    assert (h*h-600**2)*152 < 115600*1100


def check_path():
    old = [(k, k+17) for k in range(5)]
    assert len({i for pair in old for i in pair}) == 10
    edges = old+[(5, 22), (0, 22)]
    component = {22}
    for _ in range(23):
        for i, j in edges:
            if i in component or j in component:
                component.update([i, j])
    assert sorted(component) == [0, 5, 17, 22]
    assert [34-i for i in sorted(component)] == [34, 29, 17, 12]

    # The cycle steps backwards from the deleted index 38.
    path = [(38-17*i) % 39 for i in range(1, 39)]
    assert path[0] == 21 and path[-1] == 16 and len(set(path)) == 38
    assert path[1] == 4 and all(i+j == 37 for i, j in zip(path, reversed(path)))
    neighbours = {}
    for k, i in enumerate(path):
        neighbours[i] = {path[r] for r in (k-1, k+1) if 0 <= r < 38}
        assert neighbours[i] == {i+d for d in (17, -17, 22, -22) if 0 <= i+d < 38}
    weights = [abs(x-y) for x, y in zip(path, path[1:])]
    assert all(weights[i:i+2] != [22]*2 and weights[i:i+3] != [17]*3 for i in range(37))
    for walk, expected in [((0, 22, 5), (-1, 1)), ((0, 17, 34, 12, 29, 7), (3, -2))]:
        exponents = {17: 0, 22: 0}
        for i, j in zip(walk, walk[1:]):
            assert j in neighbours[i]
            exponents[abs(i-j)] += 1 if j > i else -1
        assert tuple(exponents.values()) == expected
    for k in range(38, 46):
        indices = [k-d for d in (38, 22, 17)]
        assert all(0 <= v < 38 for v in indices)
        if k == 38:
            assert indices == [0, 16, 21]
            continue
        i = k-39
        assert indices == [i+1, 17+i, 22+i]
        assert sorted(neighbours[i]) == [17+i, 22+i]
        assert sorted(neighbours[22+i]) == [i, 5+i]
        rest = neighbours[17+i]-{i}
        assert i in neighbours[17+i]
        if i < 4:
            assert {37-v for v in rest} == {3-i}
        elif i == 4:
            assert not rest
        else:
            assert rest == {i-5}


def sieve():
    values = set(range(2, 258))
    for k in range(2, 17):
        if k in values:
            values.difference_update(range(k*k, 258, k))
    return values


def offsets(primes, composites):
    return {d: {c for c in composites if c+2*d in primes}
            for i in range(1, 65) for d in (i, -i)}


def grid(primes, composites):
    for q in range(1, 66):
        plus = {(p-1)//2 % q for p in primes}
        minus = {(c-1)//2 % q for c in composites}
        if plus.isdisjoint(minus):
            return q
    raise AssertionError("No working grid")


def verify(details):
    holes = data("holes.csv", "N gap above below", 192)
    bounds = data("bounds.csv",
                  "N removed primes composites gaps missing basic test22 test38 lower grid settled",
                  95)
    primes = sieve()
    grids = {}
    retained = []
    regular = set()
    for n, count in ((127, 31), (128, 30), (129, 31)):
        assert 2**64 <= n**10 < 2**81
        pool = set(range(n, 2*n))
        for p in sorted(primes):
            if p > 8:
                break
            pool -= set(range(0, 2*n, p))
        assert len(pool) == count
        for remove in [0]+sorted(pool):
            real = (pool-{remove}) & primes
            other = (pool-{remove})-real
            assert real and other
            counts = offsets(real, other)
            gaps = {abs(d) for d, group in counts.items() if group}
            assert sum(map(len, counts.values())) == len(real)*len(other)
            missing = sorted(set(range(1, 66))-gaps)
            first = missing[0]
            basic = first+int(any(d % first == 0 for d in gaps))
            test22 = all(i == 17 or i > 21 for i in missing) and 34 in gaps
            test38 = all(i in (17, 22, 38) or i > 45 for i in missing) and 51 in gaps
            lower = 38 if test38 else 22 if test22 else 0
            lower = max(basic, lower)
            q = grid(real, other)
            assert lower <= q <= 65
            row = (n, remove, len(real), len(other), len(gaps), first, basic,
                   int(test22), int(test38), lower, q, int(lower == q))
            assert next(bounds) == list(map(str, row))
            if not remove:
                original, largest = gaps, q
                assert test22 and 29 in gaps and 51 in gaps and test38 == (n == 129)
                assert first == 17 and basic == 18 and q == lower == (38 if n == 129 else 22)
                assert [v for v in missing if v < 46] == [17, 22, 38]+([44] if n < 129 else [])
                for k in range(1, 65):
                    assert next(holes) == list(map(str, (n, k, len(counts[k]), len(counts[-k]))))
                if n == 128:
                    before = real, other, gaps
                if n == 129:
                    assert before == (real-{257}, other, gaps-{44})
                    assert counts[44] == {169} and not counts[-44]
                if details:
                    print("398 base", *row)
            else:
                assert q <= largest and gaps <= original
                if n == 129:
                    grids[remove] = q
                    if test38:
                        retained.append(remove)
                    if q == 22 and test22 and 29 in gaps:
                        regular.add(remove)

    misses = []
    if len(retained) != 20:
        misses.append("retained")
    if sum(q < 38 for q in grids.values()) != 6:
        misses.append("decreases")
    for q, target in [(22, [169, 257]), (31, [191, 253]), (33, [181, 247])]:
        if sorted(k for k in grids if grids[k] == q) != target:
            misses.append(("grid", q))
    misses.extend(("equality", k) for k in (169, 257) if k not in regular)
    if details:
        print("398 retained", len(retained), "grids", grids)
    print("398 verified 192 gap rows and 95 site bounds")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    polynomial_checks()
    numerical()
    check_path()
    verify(options.details)
