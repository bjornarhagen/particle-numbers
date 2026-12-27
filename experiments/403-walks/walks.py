"""403. Orient the graphs and grow every permitted walk from cell zero."""
import csv
from collections import Counter
from fractions import Fraction
from itertools import accumulate, product
from math import gcd, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = 7, 11, 13, 17
Q = prod(PRIMES)
B = 6
PERIOD = 64*Q


def cells(menu):
    units = [Q//p for p in PRIMES]
    if menu == 1:
        values = [0]+[i*(Q//p) for p in PRIMES for i in range(1, p)]
    elif menu == 2:
        values = [sum(x) for x in product(*[(0, u) for u in units])]
    elif menu == 3:
        values = [0]+list(accumulate(units))
    else:
        values = [i*(Q//77) for i in range(77)]
    offsets = range(-4, 5) if menu == 3 else (0,)
    result = {(64*B*v+b) % PERIOD: v % Q for v in values for b in offsets}
    assert len(result) == len(values)*len(offsets)
    return result


def graph(vertices):
    edges = {i: {} for i in vertices}
    inverse = pow(B, -1, Q)
    for i in vertices:
        for j in vertices:
            nearest = (j-i+32)//64
            a = nearest*inverse % Q
            if not a or abs(j-i-64*nearest) > 4:
                continue
            r = Q//gcd(a, Q)
            raw = Fraction(1, prod(p-1 for p in PRIMES if r % p == 0))
            assert (vertices[j]-vertices[i]) % Q == a
            edges[i][j] = a, r, raw
    return edges


def orient(edges):
    multiplicity = max(max(Counter(a for a, _, _ in row.values()).values())
                       for row in edges.values())
    edge_count = sum(map(len, edges.values()))//2
    raw = max(sum(w for _, _, w in row.values()) for row in edges.values())
    squared = max(sum(w*w for _, _, w in row.values()) for row in edges.values())
    remaining = set(edges)
    order = []
    while remaining:
        cost, vertex = min((sum(w*w for j, (_, _, w) in edges[i].items()
                                if j in remaining), i) for i in remaining)
        order.append((cost, vertex))
        remaining.remove(vertex)
    outgoing = max(c for c, _ in order)
    assert outgoing <= squared <= raw
    return len(edges), edge_count, multiplicity, order[0][1], raw, squared, outgoing


def convolution(v, length):
    value = 1
    for p in PRIMES:
        digit = v*pow(Q//p, -1, p) % p
        u = -1 if digit else p-1
        value *= (Fraction(p, p-1)**length + u*(1-Fraction(1, (p-1)**2))**length)/p
    return value


def walk(menu, vertices, edges, multiplicity):
    totals = {(j, i): [0, 0, 0, set(), Fraction(0)]
              for j in range(1, 4) for i in sorted(vertices)}
    visits = Counter()

    def grow(i, labels, used, weight):
        if used >= 256:
            j = len(labels)
            visits[labels] += 1
            assert j <= 3 and visits[labels] <= multiplicity**j
            v = sum(labels) % Q
            assert v == vertices[i]
            residual = (i-64*B*v) % PERIOD
            assert min(residual, PERIOD-residual) <= 4*j
            denominator = Q//gcd(Q, v)
            assert denominator**2 >= used
            union = gcd(used, Q)
            entry = totals[j, i]
            entry[0] += 1
            entry[1] += used != union
            entry[2] += union != denominator
            entry[3].add(labels)
            entry[4] += weight
            return 0
        dead = 0
        extended = False
        for k, (a, r, w) in edges[i].items():
            if gcd(r, used)**4 >= r:
                continue
            extended = True
            dead += grow(k, labels+(a,), used*r, weight*w*w)
        return dead if extended else 1

    dead = grow(0, (), 1, Fraction(1))
    rows = []
    for (j, i), (count, repeated, cancelled, lists, weight) in totals.items():
        bound = convolution(vertices[i], j)
        assert weight <= multiplicity**j*bound
        rows.append((menu, j, i, count, repeated, cancelled, len(lists), weight, bound))
    return dead, rows


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    weights, paths = [], []
    for menu in range(1, 5):
        vertices = cells(menu)
        edges = graph(vertices)
        stats = orient(edges)
        dead, records = walk(menu, vertices, edges, stats[2])
        weights.append((menu, *stats, dead))
        paths.extend(records)
    save("weights.csv", "menu vertices edges multiplicity first incident_raw "
         "incident_squared outgoing_squared dead", weights, 4)
    save("paths.csv", "menu length cell walks repeated cancelled lists weight convolution",
         paths, 549)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
