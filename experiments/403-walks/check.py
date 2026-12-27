"""403. Rebuild the graph from digits and check walks by endpoint."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
P = (7, 11, 13, 17)
UNIT = prod(p-1 for p in P)


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert len(table) == count+1 and table[0] == columns.split()
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def points(menu):
    if menu == 1:
        digits = [(0, 0, 0, 0)]
        for i, p in enumerate(P):
            for a in range(1, p):
                digits.append(tuple(a if j == i else 0 for j in range(4)))
    elif menu == 2:
        digits = product((0, 1), repeat=4)
    elif menu == 3:
        digits = [(1,)*k+(0,)*(4-k) for k in range(5)]
    else:
        digits = product(range(7), range(11), (0,), (0,))
    vertices = {}
    for digit in digits:
        phase = sum(F(a, p) for a, p in zip(digit, P))
        for offset in (range(-4, 5) if menu == 3 else (0,)):
            cell = (phase*6*64*17017+offset) % (64*17017)
            assert cell.denominator == 1 and cell not in vertices
            vertices[int(cell)] = digit, offset
    return vertices


def build(vertices):
    adj = {i: {} for i in vertices}
    for i, j in combinations(vertices, 2):
        a, b = vertices[i]
        c, d = vertices[j]
        if a == c or abs(b-d) > 4:
            continue
        support = frozenset(p for p, x, y in zip(P, a, c) if x != y)
        weight = UNIT//prod(p-1 for p in support)
        for u, v, left, right in ((i, j, a, c), (j, i, c, a)):
            label = tuple((y-x) % p for p, x, y in zip(P, left, right))
            adj[u][v] = label, support, weight
    return adj


def peel(adj):
    counts = [Counter(label for label, _, _ in row.values()) for row in adj.values()]
    multiplicity = max(max(c.values()) for c in counts)
    raw = max(sum(w for _, _, w in row.values()) for row in adj.values())
    degree = {i: sum(w**2 for _, _, w in row.values()) for i, row in adj.items()}
    squared = max(degree.values())
    order = []
    edges = 0
    while degree:
        i = min(degree, key=lambda x: (degree[x], x))
        order.append((i, degree.pop(i)))
        for j, (_, _, w) in adj[i].items():
            if j in degree:
                degree[j] -= w**2
                edges += 1
    outgoing = max(c for _, c in order)
    return (len(adj), edges, multiplicity, order[0][0], F(raw, UNIT),
            F(squared, UNIT**2), F(outgoing, UNIT**2))


def local(p, length):
    mass = [0]*p
    for digits in product(range(p), repeat=length):
        mass[sum(digits) % p] += (p-1)**(2*digits.count(0))
    assert sum(mass) == (p*(p-1))**length
    return [F(n, (p-1)**(2*length)) for n in mass]


def follow(path, adj):
    labels = []
    seen = set()
    product_r = raw = 1
    for i, j in zip(path, path[1:]):
        if product_r >= 256 or j not in adj[i]:
            return None
        label, support, weight = adj[i][j]
        repeat = prod(seen.intersection(support))
        if repeat**3 >= prod(support.difference(seen)):
            return None
        seen.update(support)
        product_r *= prod(support)
        raw *= weight
        labels.append(label)
    return product_r, seen, raw, tuple(labels)


def replay(menu, vertices, adj, multiplicity, paths, test, details):
    dead = {(0,)}
    done = repeats = losses = duplicates = 0
    for j in (1, 2, 3):
        factors = [local(p, j) for p in P]
        arrivals = Counter()
        for end in sorted(vertices):
            digit, offset = vertices[end]
            denominator = prod(p for p, a in zip(P, digit) if a)
            convolution = prod(f[a] for f, a in zip(factors, digit))
            count = repeated = cancelled = weight = 0
            lists = set()
            for middle in product(vertices, repeat=j-1):
                path = (0,)+middle+(end,)
                info = follow(path, adj)
                if info is None:
                    continue
                dead.discard(path[:-1])
                r, seen, raw, labels = info
                if r < 256:
                    assert j < 3
                    dead.add(path)
                    continue
                assert tuple(sum(x) % p for x, p in zip(zip(*labels), P)) == digit
                assert abs(offset) <= 4*j and denominator**2 >= r
                arrivals[labels] += 1
                lists.add(labels)
                count += 1
                repeated += r > prod(seen)
                cancelled += len(seen) > sum(bool(a) for a in digit)
                weight += raw**2
            mass = F(weight, UNIT**(2*j))
            assert mass <= multiplicity**j*convolution
            expected = (menu, j, end, count, repeated, cancelled, len(lists), mass, convolution)
            test((menu, j, end), "paths", list(map(str, expected)) == next(paths))
            if details:
                print(*expected)
            done += count
            repeats += repeated
            losses += cancelled
            duplicates += count-len(lists)
        test((menu, j), "ordered lists", max(arrivals.values(), default=0) <= multiplicity**j)
    if menu in (1, 4):
        test(menu, "no completed walks", done == 0, True)
    if menu == 2:
        test(menu, "repetition", repeats > 0, True)
        test(menu, "cancellation", losses > 0, True)
    if menu == 3:
        test(menu, "same endpoint and list", duplicates > 0, True)
    return len(dead)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    weights = read("weights.csv", "menu vertices edges multiplicity first incident_raw "
                   "incident_squared outgoing_squared dead", 4)
    paths = read("paths.csv", "menu length cell walks repeated cancelled lists weight convolution", 549)
    for menu, size in enumerate((45, 16, 45, 77), 1):
        vertices = points(menu)
        adj = build(vertices)
        summary = peel(adj)
        a = summary[2]
        raw, squared, outgoing = summary[-3:]
        test(menu, "vertices", len(vertices) == size)
        test(menu, "neighbors", a == (9 if menu == 3 else 1))
        test(menu, "ordering", outgoing <= squared <= raw)
        dead = replay(menu, vertices, adj, a, paths, test, details)
        expected = (menu, *summary, dead)
        test(menu, "weights", list(map(str, expected)) == next(weights))
        if details:
            print(*expected)
        if menu == 1:
            test(menu, "raw", raw > 1, True)
            test(menu, "outgoing", 4*outgoing < 1, True)
        if menu == 2:
            test(menu, "outgoing", 4*outgoing <= 1, True)
        if menu == 3:
            test(menu, "improvement", outgoing < squared, True)
        if menu == 4:
            test(menu, "outgoing", 4*outgoing > 1, True)
    print("403 checked 4 orientations and 549 endpoint and length totals.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
