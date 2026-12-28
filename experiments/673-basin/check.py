"""Rebuild joint flows and even orbits independently. No driver imports."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
import random

ROOT = Path(__file__).resolve().parent
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))


def parity(mass):
    p = [0, 0]
    for label, q in product((-1, 0, 1), range(-2, 3)):
        p[(label-q) % 2] += mass[q+2]
    assert sum(p) == 120
    return p


COUNTS = tuple(map(parity, LAWS))


def matrices(r):
    blocks = []
    for e in (0, 1):
        a = Q(COUNTS[0][e], 120)
        b = Q(COUNTS[1][e], 120)
        blocks.append(((1-r)*a, r*b, r*a, (1-r)*b))
    return blocks


def odds(m, z):
    a, b, c, d = m
    return (a*z+b)/(c*z+d)


def verify_constants():
    low, high = Q(119, 1000), Q(1, 6)
    g, h = matrices(low)
    a, b, c, d = g
    i, j, l, m = h
    det = (1-a)*(1-d)-b*c
    phi = (((1-d)*i+b*l)/det, ((1-d)*j+b*m)/det,
           (c*i+(1-a)*l)/det, (c*j+(1-a)*m)/det)
    assert phi[0]+phi[1] == phi[2]+phi[3] == 1
    assert 0 < phi[0]-phi[2] < Q(61, 100)
    assert odds(g, odds(g, odds(g, 1))) > 2
    last = matrices(high)[0]
    assert odds(phi, 2) < odds(last, odds(last, 1))
    assert 1+2*Q(61, 100)*Q(6, 25) < odds(last, 1)
    assert Q(6, 25)**2 > (1-2*low)**2/(100*low*(1-low))


def run(k, n):
    # Propagate an exact all-even event from the two input laws.
    unit = 10**24
    x = y = 1
    for _ in range(k-1):
        x *= COUNTS[0][0]
        y *= COUNTS[1][0]
        delta = n*(x-y)
        x, y = unit*x-delta, unit*y+delta
    return x-2*y


def draw(rng, bound):
    while True:
        value = rng.getrandbits(bound.bit_length())
        if value < bound:
            return value


def machine(k, code):
    rng = random.Random(673000+100*k+code)
    edges = []
    for i in range(k):
        inc = (i+1) % k
        if code >= 6:
            side = draw(rng, 2)
            edge = [inc, inc]
            edge[1-side] = draw(rng, k)
        elif code == 5:
            edge = [i, inc]
        else:
            edge = [inc if code == 1 else min(i+1, k-1), 0]
            if (code == 2 and i == k-2) or (code == 4 and i == k-3):
                edge = [i, i+1]
            if code == 3 and i == 0:
                edge[1] = k-1
        edges.append(edge)
    for root in range(k):
        seen = {root}
        for _ in range(k-1):
            if len(seen) == k:
                break
            seen = seen.union(*(edges[t] for t in seen))
        assert len(seen) == k
    return edges


def stationary(edges, r):
    # State-major integer transition counts. Fix weight 0 to one,
    # eliminate the other variables by gcd-reduced row combinations.
    n = 2*len(edges)
    z, den = r.as_integer_ratio()
    scale = den*120
    flow = [[0]*n for _ in range(n)]
    for i, row in enumerate(flow):
        state, law = divmod(i, 2)
        for jump, count in zip(edges[state], COUNTS[law], strict=True):
            row[2*jump+law] += count*(den-z)
            row[2*jump+1-law] += count*z
        assert sum(row) == scale
    system = []
    for j in range(1, n):
        system.append([scale*int(i == j)-flow[i][j] for i in range(1, n)]+[flow[0][j]])
    for i, pivot in enumerate(system):
        assert pivot[i] > 0
        for row in system[i+1:]:
            if row[i]:
                div = gcd(pivot[i], row[i])
                a, b = pivot[i]//div, row[i]//div
                tail = [a*row[j]-b*pivot[j] for j in range(i+1, n)]
                factor = gcd(*tail)
                row[i:] = [0]+[v//factor for v in tail]
    weights = [Q(1)]*n
    for j in range(n-1, 0, -1):
        row = system[j-1]
        rhs = Q(row[-1])-sum(row[t-1]*weights[t] for t in range(j+1, n))
        weights[j] = rhs/row[j-1]
    for j in range(n):
        assert weights[j] > 0
        assert weights[j]*scale == sum(flow[i][j]*weights[i] for i in range(n))
    norm = sum(weights[::2])
    assert norm == sum(weights[1::2])
    return [(x/norm, y/norm) for x, y in zip(weights[::2], weights[1::2], strict=True)]


def orbit(edges, r, arm, code):
    weights = stationary(edges, r)
    ratios = [x/y for x, y in weights]
    value = max(ratios)
    peak = ratios.index(value)
    if arm >= 2:
        assert value < 2
    if code == 0 and arm <= 1:
        assert value >= 2
    distances = {}
    for start in range(len(edges)):
        j = start
        for depth in range(len(edges)):
            if j == peak:
                distances[start] = depth
                break
            j = edges[j][0]
    depth = max(distances.values())
    omit = int(edges[peak][0] not in distances)
    for step in range(depth+1):
        here = {i for i, d in distances.items() if d <= step}
        following = {i for i, d in distances.items() if d <= step+1}
        before = {i for i, (e, _) in enumerate(edges) if e in here}
        assert before | {peak} == following
        if step == depth:
            assert (peak not in before) == omit
            if len(here) < len(edges):
                assert any(o in here for i, (_, o) in enumerate(edges) if i not in here)
    tv = sum(max(Q(0), a-b) for a, b in weights)
    second = sum((a-b)**2/(2*(a+b)) for a, b in weights)
    assert tv*tv <= second <= (1-2*r)**2*(second+Q(1, 25))
    return peak, depth, len(distances), omit, *value.as_integer_ratio(), *tv.as_integer_ratio()


def read(name, header):
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        yield from (tuple(map(int, row)) for row in rows)


def controls():
    sizes = [*range(4, 17), 24, 32, 48, 64]
    cutoffs = {}
    for k, row in zip(sizes, read("controls.csv", "k lower upper"), strict=True):
        size, lo, hi = row
        assert k == size and 0 <= lo < hi == lo+1 < 10**24//2
        assert run(k, lo) >= 0 > run(k, hi)
        cutoffs[k] = lo//10**12
    return cutoffs


def check(details):
    verify_constants()
    cuts = controls()
    cases = product((4, 5, 6, 8, 12, 16), range(16), range(5))
    header = "k graph arm rn rd peak depth size omitted num den tvn tvd"
    counts = [0]*4
    for (k, code, arm), row in zip(cases, read("tests.csv", header), strict=True):
        h = cuts[k]
        r = [Q(119, 1000), Q(h, 10**12), Q(h+1, 10**12), Q(1, 6), Q(1, 4)][arm]
        result = orbit(machine(k, code), r, arm, code)
        assert row == (k, code, arm, *r.as_integer_ratio(), *result), (k, code, arm)
        if result[2] == k:
            counts[0] += 1
        elif result[1] == k-2:
            counts[1+result[3]] += 1
        else:
            counts[3] += 1
    if details:
        print("full, k-2 with peak retained or omitted, other proper", counts)
    print("673 verified 480 stationary and orbit challenges and 17 cutoff brackets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
