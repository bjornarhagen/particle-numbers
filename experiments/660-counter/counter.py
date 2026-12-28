"""Optimal long-run rewards for every deterministic parity memory up to four states."""

import csv
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HAZARDS = (2, 10, 50)


@lru_cache(maxsize=None)
def canonical(rows):
    # Try each assignment of old states to new indices.
    k = len(rows)
    best = None
    for order in permutations(range(k)):
        code = 0
        for i in order:
            for destination in rows[i]:
                code = code*k+order.index(destination)
        if best is None or code < best:
            best = code
    return k, best


def closed(rows):
    # Bit sets of reachable states, followed by mutual reachability.
    k = len(rows)
    reach = [(1 << i) | (1 << a) | (1 << b) for i, (a, b) in enumerate(rows)]
    for j in range(k):
        for i in range(k):
            if reach[i] & (1 << j):
                reach[i] |= reach[j]
    for mask in sorted(set(reach)):
        states = [i for i in range(k) if mask & (1 << i)]
        if all(reach[i] == mask for i in states):
            yield canonical(tuple(tuple(states.index(j) for j in rows[i]) for i in states))


def catalog(k):
    machines, copies = Counter(), Counter()
    edges = tuple(product(range(k), repeat=2))
    for labels in product(edges, repeat=k):
        components = tuple(sorted(closed(labels)))
        assert components
        machines[components] += 1
        if components[0][0] == k:
            copies[components[0]] += 1
    assert sum(machines.values()) == k**(2*k)
    return machines, copies


def stationary(k, code, h):
    # Enumerate joint states in memory-major order. Columns are sources.
    size = 2*k
    matrix = [[-500 if r == c else 0 for c in range(size)] for r in range(size)]
    for i in reversed(range(k)):
        for parity in (1, 0):
            code, dest = divmod(code, k)
            for old, now in product(range(2), repeat=2):
                weight = (3 if old == parity else 2)*(h if old != now else 100-h)
                matrix[2*dest+now][2*i+old] += weight
    assert code == 0 and all(sum(col) == 0 for col in zip(*matrix))

    # Solve the stationary equations with last component fixed at one.
    # Any one row is redundant for an irreducible column-stochastic kernel.
    for i in range(size-1):
        pivot = next(t for t in range(i, size-1) if matrix[t][i])
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        for j in range(i+1, size-1):
            row = [matrix[j][t]*matrix[i][i]-matrix[i][t]*matrix[j][i] for t in range(size)]
            g = gcd(*row)
            assert g > 0
            matrix[j] = [x//g for x in row]
    v = [Q(1)]*size
    for i in reversed(range(size-1)):
        v[i] = -sum(matrix[i][j]*v[j] for j in range(i+1, size))/matrix[i][i]
    common = lcm(*(value.denominator for value in v))
    weights = tuple(int(x*common) for x in v)
    assert min(weights) > 0 and gcd(*weights) == 1
    assert sum(weights[::2]) == sum(weights[1::2])
    return weights


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def main():
    tests, controls = [], []
    rewards = {}
    for k in range(1, 5):
        catalogued, copies = catalog(k)
        for h in HAZARDS:
            for size, code in sorted(copies):
                assert size == k
                joint = stationary(k, code, h)
                mass = sum(joint[::2])
                gains = [a-2*b for a, b in zip(joint[::2], joint[1::2], strict=True)]
                mask = sum(1 << i for i, g in enumerate(gains) if g > 0)
                surplus = sum(max(0, g) for g in gains)
                correct = 140*mass+30*surplus
                shift = 140*mass+20*surplus
                weights = joint+(0,)*(8-2*k)
                tests.append((k, h, code, copies[k, code], mass, *weights, mask, correct, shift))
                rewards[k, code, h] = Q(correct, 240*mass)

            some = every = 0
            best = None
            for group, count in catalogued.items():
                values = [(rewards[n, c, h], -n, -c) for n, c in group]
                if min(values)[0] > Q(7, 12):
                    every += count
                if max(values)[0] > Q(7, 12):
                    some += count
                if best is None or max(values) > best:
                    best = max(values)
            win, size, code = best
            row = (k, h, sum(catalogued.values()), sum(copies.values()), len(copies),
                   some, every, -size, -code, win.numerator, win.denominator)
            controls.append(row)
            print("660", row, flush=True)
    write("tests.csv", "k H code copies mass A0 B0 A1 B1 A2 B2 A3 B3 mask correct shift", tests)
    write("controls.csv", "k H total strong orbits possible guaranteed bestK bestCode num den", controls)


if __name__ == "__main__":
    main()
