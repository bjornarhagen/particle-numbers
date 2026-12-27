"""397. Reconstruct mixed splits and witnesses from separate residue tables."""
import argparse
import csv
from collections import Counter
from functools import lru_cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        rows = list(csv.reader(stream))
    assert rows[0] == columns.split() and len(rows) == count+1
    assert all(len(row) == len(rows[0]) for row in rows)
    return iter(rows[1:])


@lru_cache(None)
def prime(n):
    return all(n % j for j in range(2, isqrt(n)+1))


def classify(n):
    z = 0
    while 2**((z+1)**2) <= n**10:
        z += 1
    yes, no, kept = [], [], []
    for m in range(n, 2*n):
        (yes if prime(m) else no).append(m)
        if all(m % j for j in range(2, z+1)):
            kept.append(m)
    assert [m for m in kept if prime(m)] == yes
    yield 0, yes, no
    yield z, yes, [m for m in kept if not prime(m)]


def reconstruct(k, n, z, primes, composites):
    allowed = set(primes+composites)
    path_length = dict.fromkeys(primes, 0)
    levels = []
    for j in range(k+1):
        q = 2**j
        groups = Counter(p % q for p in primes)
        single = {r for r in groups if groups[r] == 1}
        negative = {m % q for m in composites}
        children = {m % (2*q) for m in allowed}
        branches = {r for r in groups if r in children and r+q in children}
        mixed = branches & negative
        assert single & branches <= mixed <= groups.keys()
        for p in primes:
            path_length[p] += p % q in mixed
        levels.append((len(groups), len(single), len(single & branches), mixed))

    d = max(path_length.values())
    p = min(v for v in primes if path_length[v] == d)
    t = sum(len(mixed) for _, _, _, mixed in levels)
    rows = []
    for j, (count, single, sibling, mixed) in enumerate(levels):
        q = 2**j
        target = (p+q) % (2*q)
        start = n+(target-n) % (2*q)
        least = next((m for m in range(start, 2*n, 2*q) if m in allowed), 0)
        rows.append((k, n, z, j, count, single, sibling, len(mixed), int(p % q in mixed), least))
    last = max(j for j in range(k+1) if rows[j][-2])
    q = 2**last
    c = next(m for m in composites if m % q == p % q)
    assert all(m % (2*q) != c % (2*q) for m in primes)
    assert all(m % (2*q) != p % (2*q) for m in composites)
    assert rows[last][-1] == c
    return (k, n, z, len(primes), len(composites), t, d, p, c), rows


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

    trees = read("trees.csv", "k N z primes composites T D p c", 198)
    levels = read("depths.csv", "k N z j occupied single sibling mixed flag least", 2376)
    rises = {1: 0, 16: 0}
    for k in range(7, 16):
        h, mid = 2**k, 3*2**(k-1)
        cases = [h, h+1, h+h//4, mid-1, mid]
        cases.extend(mid+2**i for i in range(5))
        cases.append(2*h-h//4)
        for n in cases:
            for z, primes, composites in classify(n):
                key = n, z
                tree, rows = reconstruct(k, n, z, primes, composites)
                test(key, "tree", list(map(str, tree)) == next(trees))
                if details:
                    print(*tree)
                a, b, t, d, p, c = tree[3:]
                test(key, "bounds", min(a, b) > 0 and 1 <= d <= t < a+b
                     and t <= sum(min(2**j, a) for j in range(k+1)) and d <= k+1)
                test(key, "depth", d <= k+1-int(n == h or bool(z))-int(z > 0 and n <= mid))
                for row in rows:
                    test((*key, row[3]), "level", list(map(str, row)) == next(levels))
                    if details:
                        print(*row)
                test(key, "counts", sum(r[7] for r in rows) == t and sum(r[8] for r in rows) == d)
                test(key, "siblings", all(not r[8] or r[9] > 0 for r in rows))
                last = max(r[3] for r in rows if r[8])
                test(key, "last", (p-c) % 2**(last+1) == 2**last)
                if not z:
                    full_t, full_d = t, d
                else:
                    test(key, "screening", t <= full_t and d <= full_d)
                    if n-mid in rises:
                        rises[n-mid] += d == k
                if n in (h, h+h//4, mid, mid+h//4):
                    expected = k-1+int(n > mid) if z else k+int(n > h)
                    test(key, "adaptive", d == expected, True)
                if n == h:
                    if not z:
                        test(key, "above primes", t > a, True)
                    else:
                        test(key, "strict drop", t < full_t, True)
                        if k == 15:
                            test(key, "above primes", t > a, True)
                            test(key, "below three quarters", 4*t < 3*full_t, True)
    test(1, "some rise", rises[1] > 0, True)
    test(1, "some below", rises[1] < 9, True)
    test(16, "at least five", rises[16] >= 5, True)
    print("397 checked 198 trees and 2,376 depth records.")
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
