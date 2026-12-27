"""365. Independently count mistakes with each possible second semicircle."""
import argparse
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    items = []
    for n in range(start, 2*start):
        if any(n % d == 0 for d in range(2, z+1)):
            continue
        composite = any(n % d == 0 for d in range(z+1, isqrt(n)+1))
        items.append((n, int(composite)))
    c = sum(label for _, label in items)
    p = len(items)-c
    assert p > 0 and c > 0
    return z, p, c, items


def partitions(q, ties):
    m = q//2
    entries = []
    for a in range(1, m+1):
        ring = [set() for _ in range(q)]
        for i in range(q):
            ring[i*a % q].add(i)
        for r in range(q):
            start = ring[r]
            left = set().union(*(ring[(r+i) % q] for i in range(1, m+1)))
            right = set(range(q))-left-start
            cells = (left, right, start) if ties else (left | start, right)
            entries.append(tuple(map(frozenset, cells)))
    assert len(entries) == m*q
    return entries


def key(cells):
    return frozenset(frozenset(c) for c in cells if c)


def verify_rotations(q, ties, entries):
    direct = set(map(key, entries))
    merged = set()
    if ties:
        for left, right, edge in entries:
            merged.add(key((left | edge, right)))
            merged.add(key((left, right | edge)))
    # In units of a quarter mark the potential hits are even and
    # the midpoints are odd. Check all slopes, including reversals.
    for a in range(q):
        for t in range(4*q):
            cells = [[], [], []]
            for i in range(q):
                angle = (4*a*i-t) % (4*q)
                if ties and angle in (0, 2*q):
                    cells[2].append(i)
                else:
                    cells[int(angle >= 2*q)].append(i)
            result = key(cells)
            if a == 0:
                assert len(result) == 1
            elif ties and t % 2:
                assert result in merged
            else:
                assert result in direct


def branch_losses(q, ties, cell, masses):
    # Keep one first answer. At a given second slope, take prefix
    # sums around two copies of the circle for all rotations at once.
    m = q//2
    losses = []
    for a in range(1, m+1):
        p = [0]*q
        c = [0]*q
        for i in cell:
            pos, neg = masses[i]
            p[a*i % q] += pos
            c[a*i % q] += neg
        pp, cc = [0], [0]
        for x, y in zip(p+p, c+c):
            pp.append(pp[-1]+x)
            cc.append(cc[-1]+y)
        for r in range(q):
            start = r+int(ties)
            stop = r+m+1
            lost = min(pp[stop]-pp[start], cc[stop]-cc[start])
            lost += min(pp[r+q]-pp[stop], cc[r+q]-cc[stop])
            if ties:
                lost += min(p[r], c[r])
            losses.append(lost)
    return losses


def evaluate(q, ties, entries, items, p, c):
    masses = [[0, 0] for _ in range(q)]
    for n, label in items:
        masses[n % q][label] += (c, p)[label]
    whole = sum(min(pair) for pair in masses)
    singles, pairs, roots = [], [], []
    branches = {}
    for entry in entries:
        single, adaptive = 0, 0
        by_second = [0]*len(entries)
        for cell in entry:
            single += min(sum(masses[i][label] for i in cell) for label in (0, 1))
            if cell not in branches:
                branches[cell] = branch_losses(q, ties, cell, masses)
            losses = branches[cell]
            assert len(losses) == len(entries)
            adaptive += min(losses)
            by_second = [x+y for x, y in zip(by_second, losses)]
        singles.append(single)
        pairs.extend(by_second)
        roots.append(adaptive)
    groups = singles, pairs, roots
    minima = tuple(map(min, groups))
    counts = tuple(g.count(v) for g, v in zip(groups, minima))
    return tuple(1-F(v, 2*p*c) for v in minima+(whole,)), counts


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, case, name, agrees, passed):
        if not agrees:
            self.open.append((case, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((case, name))


def load(name):
    columns = ("N z q primes composites menu single fixed adaptive whole "
               "single_winners fixed_winners adaptive_winners")
    with (BASE/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == columns.split()
        rows = list(table)
    assert len(rows) == 12
    return iter(rows)


def check(details):
    tables = {"binary": load("binary.csv"), "ties": load("ties.csv")}
    choices = {}
    for q in (25, 29, 33):
        for name in tables:
            ties = name == "ties"
            entries = partitions(q, ties)
            verify_rotations(q, ties, entries)
            choices[q, name] = entries

    tests = Tests()
    for n in (128, 256, 1024, 8192):
        z, p, c, items = classroom(n)
        for q in (25, 29, 33):
            scores = {}
            matched = True
            for name, rows in tables.items():
                case = n, q, name
                entries = choices[q, name]
                size = len(entries)
                rates, counts = evaluate(q, name == "ties", entries, items, p, c)
                row = (n, z, q, p, c, size, *rates, *counts)
                ok = next(rows) == list(map(str, row))
                scores[name] = rates
                matched = matched and ok
                single, fixed, adaptive, whole = rates
                valid = all(1 <= x <= y for x, y in zip(counts, (size, size**2, size)))
                tests.record(case, "fields", ok, True)
                tests.record(case, "winner counts", ok, valid)
                tests.record(case, "order", ok, F(1, 2) <= single <= fixed <= adaptive <= whole <= 1)
                if q != 25:
                    tests.record(case, "feedback beats fixed", ok, adaptive > fixed)
                elif name == "ties":
                    tests.record(case, "single below whole", ok, single < whole)
                if details:
                    print("N", n, "q", q, name, *rates, "winners", *counts)

            binary, ties = scores["binary"], scores["ties"]
            case = n, q
            tests.record(case, "whole mark", matched, binary[3] == ties[3])
            for i, budget in enumerate(("single", "fixed", "adaptive")):
                tests.record(case, budget+" tie monotonicity", matched, ties[i] >= binary[i])
            if q != 25:
                tests.record(case, "adaptive ties beat binary", matched, ties[2] > binary[2])

    assert all(next(rows, None) is None for rows in tables.values())
    assert tests.hits+len(tests.misses)+len(tests.open) == 148
    print("365 checked all rotations and 24 comparisons of observation budgets.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
