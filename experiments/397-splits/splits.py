"""397. Build the binary residue tree and find a longest mixed path."""
import csv
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def lists(n):
    z = isqrt((n**10).bit_length()-1)
    size = 2*n
    prime = bytearray([1])*size
    prime[:2] = bytes(2)
    allowed = prime.copy()
    for j in range(2, isqrt(size-1)+1):
        if prime[j]:
            prime[j*j::j] = bytes(len(range(j*j, size, j)))
            if j <= z:
                allowed[j::j] = bytes((size-1)//j)
    primes = [i for i in range(n, size) if prime[i]]
    composites = [i for i in range(n, size) if not prime[i]]
    assert all(allowed[i] for i in primes)
    yield 0, primes, composites
    yield z, primes, [i for i in composites if allowed[i]]


def children(group, digit):
    pair = ([], [])
    for item in group:
        pair[(item >> digit) & 1].append(item)
    return pair


def first_digit(p, c):
    diff = p ^ c
    assert diff
    return (diff & -diff).bit_length()-1


def costs(k, n, z, primes, composites):
    levels = [[0]*4 for _ in range(k+1)]

    def visit(j, yes, no):
        if j > k:
            assert len(yes) == 1 and not no
            return 0, yes[0], 0
        positive = children(yes, j)
        negative = children(no, j)
        split = all(a or b for a, b in zip(positive, negative))
        mixed = split and bool(no)
        levels[j][0] += 1
        levels[j][1] += len(yes) == 1
        levels[j][2] += len(yes) == 1 and split
        levels[j][3] += mixed

        # A branch without primes has no further mixed splits.
        branches = (visit(j+1, a, b) for a, b in zip(positive, negative) if a)
        depth, p, c = min(branches, key=lambda row: (-row[0], row[1]))
        if mixed and not depth:
            c = min(no)
        return depth+mixed, p, c

    d, p, c = visit(0, primes, composites)
    last = first_digit(p, c)
    siblings = [0]*(k+1)
    for m in primes+composites:
        if m != p:
            j = first_digit(m, p)
            if not siblings[j] or m < siblings[j]:
                siblings[j] = m
    t = sum(row[3] for row in levels)
    tree = k, n, z, len(primes), len(composites), t, d, p, c
    rows = [(k, n, z, j, *values, int(j <= last and siblings[j] > 0), siblings[j])
            for j, values in enumerate(levels)]
    assert sum(row[-2] for row in rows) == d and siblings[last] == c
    return tree, rows


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    trees, depths = [], []
    for k in range(7, 16):
        h = 1 << k
        middle = [3*h//2+i for i in (-1, 0, 1, 2, 4, 8, 16)]
        for n in (h, h+1, 5*h//4, *middle, 7*h//4):
            for data in lists(n):
                tree, rows = costs(k, n, *data)
                trees.append(tree)
                depths.extend(rows)
    save("trees.csv", "k N z primes composites T D p c", trees, 198)
    save("depths.csv", "k N z j occupied single sibling mixed flag least", depths, 2376)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
