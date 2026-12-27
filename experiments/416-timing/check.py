"""Verify every timing range and shortest-path witness independently."""

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SIZES = [16, 17, 23, 24, 25, 27, 31, 32, 33, 47, 48, 49, 63, 64, 65]


def table(name, fields):
    with (BASE/name).open("r", encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == fields.split()
        return iter(list(rows))


def labels():
    products = {i*j for i in range(2, 65) for j in range(2, 129//i+1)}
    primes = sorted(set(range(2, 130))-products)
    assert primes == [
         2,  3,  5,  7, 11, 13, 17, 19, 23, 29, 31,
        37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
        83, 89, 97, 101, 103, 107, 109, 113, 127,
    ]
    return primes


def first_difference(m, n):
    v = m ^ n
    return (v & -v).bit_length()-1


def bits(n, allowed, wrong):
    count, modulus = 0, 1
    while allowed & wrong:
        modulus *= 2
        keep = {m for m in allowed if (m-n) % modulus == 0}
        count += keep != allowed
        allowed = keep
        assert n in allowed
    return count


def global_cover(N, n, wrong, primes):
    # Generate classes by separating each opposite count from n.
    # Only the first separating power of a given prime can be needed.
    families = {}
    all_sets = set()
    for m in sorted(wrong):
        sets = set()
        for p in primes:
            if p > N:
                break
            q = p
            while (m-n) % q == 0:
                q *= p
            if q <= N:
                sets.add(frozenset(x for x in wrong if (x-m) % q == 0))
        assert 1 <= len(sets) <= 18
        families[m] = tuple(sorted(sets, key=lambda s: (-len(s), sorted(s))))
        all_sets.update(sets)
    return families, all_sets


def shortest(N, n, wrong, primes, upper):
    families, classes = global_cover(N, n, wrong, primes)
    visited = 0

    @lru_cache(None)
    def feasible(left, budget):
        nonlocal visited
        visited += 1
        if visited > 1_000_000:
            raise RuntimeError(f"Unresolved search for {n} in range {N}")
        if not left or budget >= len(left):
            return True
        if not budget:
            return False
        pivot = max(left)
        choices = {group & left for group in families[pivot]}
        if left in choices:
            return True
        if budget == 1:
            return False
        sizes = sorted(len(c & left) for c in classes)
        if sum(sizes[-budget:]) < len(left):
            return False
        keep = [s for s in choices if not any(s < t for t in choices)]
        for candidate in sorted(keep, key=lambda s: (-len(s), sorted(s))):
            if feasible(left-candidate, budget-1):
                return True
        return False

    lo, hi = -1, upper
    assert feasible(wrong, hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if feasible(wrong, mid):
            hi = mid
        else:
            lo = mid
    feasible.cache_clear()
    return hi, visited


def prove_witness(saved, N, mode, n, depth, allowed, primes):
    possible = allowed.copy()
    certain = 1
    for step in (range(1, depth+1) if depth else [0]):
        fields = next(saved)
        q, u = map(int, fields[5:7])
        if depth:
            assert 2 <= q <= N and 0 <= u < q
            excluded = set(range(u, 2*N, q))
            assert possible & excluded and n not in excluded
            possible -= excluded
            if (2*(n-u)) % (2*q) != q:
                certain = 0
        else:
            assert (q, u) == (0, 0)
        row = N, mode, n, depth, step, q, u, len(possible), certain
        assert fields == list(map(str, row)), row
    assert possible <= set(primes)
    return certain


def avg(values):
    return Fraction(sum(values), len(values)) if values else 0


def stats(group, costs):
    data = sorted(costs[m] for m in group)
    return (data[0], data[-1], avg(data)) if data else (0, 0, 0)


def verify(N, mode, primes, saved, tallies, checks, verbose):
    z = isqrt((N**10).bit_length()-1) if mode else 0
    small = {p for p in primes if p <= z}
    counts = set(range(N, 2*N))
    for p in small:
        counts.difference_update(range(0, 2*N, p))
    yes = counts.intersection(primes)
    no = counts-yes
    limit = 0
    while 2**limit < N:
        limit += 1

    def bad(depth):
        b = depth+len(small)
        return sum(p < N and p*2**b <= N for p in primes) > b

    bound = 0
    while bad(bound):
        bound += 1
    d, f, g, peak = {}, {}, {}, 0
    for n in sorted(counts):
        wrong = frozenset(no if n in yes else yes)
        f[n] = len({first_difference(m, n) for m in wrong})
        g[n] = bits(n, counts, wrong)
        d[n], work = shortest(N, n, wrong, primes, g[n])
        peak = max(peak, work)
        assert d[n] <= f[n] <= g[n] <= limit
        assert wrong or g[n] == 0
        if n in yes:
            assert not bad(d[n])

    p, c = stats(yes, d), stats(no, d)
    means = [avg(v.values()) for v in (d, f, g)]
    gap = {m for m in counts if d[m] < f[m]}
    row = (N, mode, z, len(counts), len(yes), bound, *p, *c, *means,
           len(gap & yes), len(gap & no))
    assert next(tallies) == list(map(str, row)), row
    if verbose:
        print("416", *row, "peak", peak)
    certain = None
    if yes:
        length, n = min((d[m], m) for m in yes)
        certain = prove_witness(saved, N, mode, n, length, counts, primes)

    checks[N, mode, "prime"] = len(yes) > 0
    checks[N, mode, "cap"] = peak < 1_000_000
    if mode:
        if N in (25, 27, 63, 64, 65):
            checks[N, "singleton"] = len(no) == 1
            checks[N, "length"] = {d[m] for m in yes} == {1}
            checks[N, "order"] = p[2] < c[2]
        else:
            checks[N, "unmixed"] = yes == counts
    else:
        checks[N, "composite"] = c[0] == 1
        checks[N, "means"] = c[2] < p[2]
        checks[N, "bits"] = means[0] < means[2]
        if N == 64:
            checks["five"] = p[0] == 5
            checks["bound"] = bound < p[0]
            checks["gap"] = bool(yes & gap)
            checks["chance"] = certain == 0
    return len(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    tallies = table("depths.csv", "N screen z count primes B p_min p_max p_mean "
                    "c_min c_max c_mean mean forced bits p_gap c_gap")
    saved = table("witnesses.csv", "N screen target depth step q u left certain")
    primes = labels()
    total, checks = 0, {}
    for N in SIZES:
        for mode in [0, 1]:
            total += verify(N, mode, primes, saved, tallies, checks, args.details)
    assert next(saved, None) is None and next(tallies, None) is None
    print("416 verified 30 promises and", total, "targets")
    print("Forecast misses", [name for name, passed in checks.items() if not passed])
