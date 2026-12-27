"""398. Moment tests for the three open screened site counts of 393."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
HEADERS = ("N gap above below",
           "N removed primes composites gaps missing basic test22 test38 lower grid settled")
TEST22 = set(range(1, 22)) - {17} | {34}
TEST38 = set(range(1, 46)) - {17, 22, 38} | {51}


class Terms(dict):
    """Integer Laurent polynomials in x,y,z."""

    def __add__(self, other):
        result = Terms(self)
        for power, coeff in other.items():
            result[power] = result.get(power, 0)+coeff
            if not result[power]:
                del result[power]
        return result

    def __mul__(self, other):
        result = Terms()
        for (x, y, z), a in self.items():
            for (i, j, k), b in other.items():
                result = result + Terms({(x+i, y+j, z+k): a*b})
        return result

    def __sub__(self, other):
        return self + Terms({power: -n for power, n in other.items()})


def mono(i, j, k=0):
    return Terms({(i, j, k): 1})


def algebra():
    one = mono(0, 0)
    x, y, z = mono(1, 0), mono(0, 1), mono(0, 0, 1)
    inv, r, reciprocal = mono(-1, -1), mono(1, -1), mono(-1, 1)
    c = x*x-y*y
    d = (one-x*x-y*y)*inv
    e = x*(x+y)
    a, b = r*(one-c), reciprocal*(one+c)
    assert a == x*y+x*y+x*x*d
    assert b == a-c*d and a*b == one-c*c
    assert (z+c*r)*(z-c*reciprocal)-a*b == z*z+z*c*c*inv-one
    left = e*((one-c)*d-c*r)-a*a*reciprocal
    right = one-e-e+y*(x+y)*c-r*c*c
    assert left == right
    assert x*y*(one-right) == x*x*c*c+x*y*(x+x-y*c)*(x+y)


def margins():
    x0, y0 = F(62, 100), F(708, 1000)
    assert x0**2 < F(1, 2) and 1-3*x0**2+x0**4 < 0 and 2*y0**2 > 1
    a, b, gap, scale = map(F, (".292", ".206", ".416", ".174"))
    assert 1-y0 == a and y0*a > b and 2*y0-1 == gap and gap**2 < scale
    assert a*a + 2*a*b/scale + b/(2*gap) > 1
    low, scale = F(".186"), F(".152")
    assert 1/(2*x0)-x0 > low
    assert x0-low == F(".434") and x0+low == F(".806")
    assert (x0-low)**2*(x0+low) < scale
    assert (2*x0**3)**2 < 27*F(".1")**2
    for lower, upper, xy in [(F(".5"), F(".6"), F(".14")),
                             (F(".6"), x0, F(".1156"))]:
        assert F(1, 2)-upper**2 == xy
        assert lower**2+xy*(2*lower-F(".1"))/scale > 1


def graph():
    # All possible off-diagonal entries within the first 23 columns.
    small = {i: {j for j in range(23) if i != j and abs(i-j) not in TEST22}
             for i in range(23)}
    assert all(len(small[i]-{22}) <= 1 for i in range(22))
    assert small[22] == {0, 5} and small[0] == {17, 22}
    assert small[17] == {0} and small[5] == {22}
    assert {34-i for i in [0, 5, 17, 22]} == {34, 29, 17, 12}
    assert {34, 29, 12} <= TEST22 | {29}

    adj = {i: {j for j in range(38) if i != j and abs(j-i) not in TEST38}
           for i in range(38)}
    path = [21]
    while path[-1] != 16:
        step, = adj[path[-1]] - set(path)
        path.append(step)
    assert len(path) == 38 and set(path) == set(range(38))
    assert path == [37-i for i in reversed(path)]
    for k, v in enumerate(path):
        assert adj[v] == set(path[max(0, k-1):k]+path[k+1:k+2])
        assert sum(abs(v-w) == 22 for w in adj[v]) <= 1
        if {v-17, v+17} <= adj[v]:
            assert all(not {w-17, w+17} <= adj[w] for w in adj[v])
    assert adj[21] == {4}
    for walk, signs in [([0, 22, 5], [22, -17]),
                        ([0, 17, 34, 12, 29, 7], [17, 17, -22, 17, -22])]:
        assert [j-i for i, j in zip(walk, walk[1:]) if j in adj[i]] == signs
    assert {i for i in range(38) if 38-i not in TEST38} == {0, 16, 21}
    for i in range(7):
        assert {j for j in range(38) if 39+i-j not in TEST38} == {i+1, i+17, i+22}
        assert adj[i] == {i+17, i+22} and adj[i+22] == {i, i+5}
        extra = {37-(3-i)} if i < 4 else set() if i == 4 else {i-5}
        assert adj[i+17] == {i} | extra


def summary(n, deleted, primes, composites, gaps):
    counts = len(primes)-int(deleted in primes), len(composites)-int(deleted in composites)
    assert min(counts) > 0 and gaps and max(gaps) <= 64
    missing = next(k for k in range(1, 66) if k not in gaps)

    def collision(q):
        return any(k in gaps for k in range(q, 65, q))

    basic = missing+int(collision(missing))
    t22, t38 = int(TEST22 <= gaps), int(TEST38 <= gaps)
    lower = max(basic, 22*t22, 38*t38)
    grid = next(q for q in range(1, 66) if not collision(q))
    assert 0 < lower <= grid
    settled = int(lower == grid)
    return (n, deleted, *counts, len(gaps), missing, basic, t22, t38, lower, grid, settled)


def compute():
    algebra()
    margins()
    graph()
    holes, rows, tests = [], [], {}
    for n in (127, 128, 129):
        allowed = [i for i in range(n, 2*n) if all(i % d for d in (2, 3, 5, 7))]
        primes = {i for i in allowed if all(i % d for d in range(2, isqrt(i)+1))}
        composites = set(allowed)-primes
        assert len(allowed) == (30 if n == 128 else 31)
        pairs = [(p, c, (p-c)//2) for p in primes for c in composites]
        dist = Counter(k for _, _, k in pairs)
        original = {abs(k) for k in dist}
        assert original <= set(range(1, 65))
        assert set(range(1, 46))-original == ({17, 22, 38} if n == 129 else {17, 22, 38, 44})
        assert 51 in original
        assert [(p, c) for p, c, k in pairs if abs(k) == 44] == (
            [(257, 169)] if n == 129 else [])
        section = [(n, k, dist[k], dist[-k]) for k in range(1, 65)]
        assert sum(a+b for _, _, a, b in section) == len(primes)*len(composites)
        holes.extend(section)
        if n == 128:
            previous = primes, composites, original
        if n == 129:
            assert previous == (primes-{257}, composites, original-{44})
        base = summary(n, 0, primes, composites, original)
        grid = 38 if n == 129 else 22
        assert base[5:] == (17, 18, 1, int(n == 129), grid, grid, 1)
        assert 29 in original
        rows.append(base)
        reduced = {}
        retained = 0
        for remove in allowed:
            after = dist-Counter(k for p, c, k in pairs if remove in (p, c))
            gaps = {abs(k) for k in after}
            row = summary(n, remove, primes, composites, gaps)
            assert gaps <= original and row[10] <= grid
            rows.append(row)
            if n == 129:
                retained += row[8]
                if row[10] < grid:
                    reduced[remove] = row[10]
                if remove in (169, 257):
                    tests["equality", remove] = bool(row[7]) and 29 in gaps and row[10] == 22
        if n == 129:
            tests["retained"] = retained == 20
            tests["decreases"] = len(reduced) == 6
            for q, forecast in [(22, {169, 257}), (31, {191, 253}), (33, {181, 247})]:
                tests["grid", q] = {i for i, value in reduced.items() if value == q} == forecast
            print("398 retained", retained, "smaller grids", reduced)
    print("Forecast misses", [k for k, ok in tests.items() if not ok])
    assert len(holes) == 192 and len(rows) == 95
    return holes, rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, fields, rows in zip(("holes", "bounds"), HEADERS, compute(), strict=True):
        with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
        print("398", name, len(rows))
