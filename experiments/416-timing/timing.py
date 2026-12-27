"""Shortest possible paths to a certain label, and two deterministic costs."""

import csv
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
RANGES = 16, 17, 23, 24, 25, 27, 31, 32, 33, 47, 48, 49, 63, 64, 65
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
          59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127}
DEPTH = ("N screen z count primes B p_min p_max p_mean c_min c_max c_mean "
         "mean forced bits p_gap c_gap").split()
PATH = "N screen target depth step q u left certain".split()


def promise(N, screen):
    z = 0
    if screen:
        while 2**((z+1)**2) <= N**10:
            z += 1
    removed = [p for p in PRIMES if p <= z]
    counts = [m for m in range(N, 2*N) if all(m % p for p in removed)]
    return z, counts, len(removed)


def necessary(N, r, d):
    b = d+r
    limit = min(N-1, N >> b)
    return sum(p <= limit for p in PRIMES) <= b


def bit_tree(counts):
    costs = {}

    def visit(group, k, depth):
        if not PRIMES.intersection(group) or PRIMES.issuperset(group):
            costs.update((m, depth) for m in group)
            return
        zero = [m for m in group if not ((m >> k) & 1)]
        one = [m for m in group if (m >> k) & 1]
        cost = depth + int(bool(zero and one))
        if zero:
            visit(zero, k+1, cost)
        if one:
            visit(one, k+1, cost)

    visit(counts, 0, 0)
    return costs


def choices(N, target, opposite):
    # A larger class is at least as useful as any of its subsets.
    first = {}
    for q in range(2, N+1):
        masks = [0]*q
        for i, m in enumerate(opposite):
            masks[m % q] |= 1 << i
        for u, mask in enumerate(masks):
            if mask and u != target % q:
                first.setdefault(mask, (q, u))
    maximal = {}
    for mask in sorted(first, key=int.bit_count, reverse=True):
        if not any(mask & prior == mask for prior in maximal):
            maximal[mask] = first[mask]
    return maximal


def search(N, target, opposite, upper):
    cover = choices(N, target, opposite)
    options = {bit: [m for m in cover if m & bit]
               for bit in (1 << i for i in range(len(opposite)))}
    assert all(1 <= len(v) <= 18 for v in options.values())
    priority = sorted(options, key=lambda bit: len(options[bit]))
    work = 0

    @lru_cache(None)
    def visit(left, k):
        nonlocal work
        work += 1
        if work > 1_000_000:
            raise RuntimeError(f"Unresolved: state limit at N={N}, target={target}")
        if not left:
            return ()
        if not k:
            return None
        sizes = sorted(((m & left).bit_count() for m in cover), reverse=True)
        if sum(sizes[:k]) < left.bit_count():
            return None
        bit = next(b for b in priority if b & left)
        order = sorted(options[bit], key=lambda m: (-(m & left).bit_count(), cover[m]))
        for m in order:
            rest = visit(left & ~m, k-1)
            if rest is not None:
                return (cover[m],) + rest
        return None

    for d in range(upper+1):
        path = visit((1 << len(opposite))-1, d)
        if path is not None:
            assert len(path) == d
            visit.cache_clear()
            return path, work
    raise AssertionError("No cover within the bit bound")


def witness(N, screen, n, path, counts):
    prefix = N, screen, n, len(path)
    if not path:
        assert PRIMES.issuperset(counts)
        yield (*prefix, 0, 0, 0, len(counts), 1)
        return
    left = set(counts)
    forced = True
    for i, (q, u) in enumerate(path, 1):
        assert 0 <= u < q <= N and q >= 2
        keep = {m for m in left if m % q != u}
        assert n in keep and keep < left
        left = keep
        forced = forced and 2*((n-u) % q) == q
        yield (*prefix, i, q, u, len(keep), int(forced))
    assert PRIMES.issuperset(left)


def mean(values):
    return Fraction(sum(values), len(values)) if values else 0


def group(data, keys):
    values = [data[m] for m in keys]
    return min(values, default=0), max(values, default=0), mean(values)


def run(N, screen, tests):
    z, counts, r = promise(N, screen)
    limit = (N-1).bit_length()
    bound = next(d for d in range(limit+1) if necessary(N, r, d))
    primes = sorted(PRIMES.intersection(counts))
    others = sorted(set(counts)-PRIMES)
    bits = bit_tree(counts)
    depths, forced, paths = {}, {}, {}
    peak = 0
    for n in counts:
        opposite = others if n in PRIMES else primes
        forced[n] = len({(m-n) & -(m-n) for m in opposite})
        paths[n], work = search(N, n, opposite, bits[n])
        peak = max(peak, work)
        depths[n] = len(paths[n])
        assert depths[n] <= forced[n] <= bits[n] <= limit
        if n in PRIMES:
            assert necessary(N, r, depths[n])
    if not primes or not others:
        assert not any(bits.values())
    p = group(depths, primes)
    c = group(depths, others)
    gaps = [sum(depths[m] < forced[m] for m in label) for label in (primes, others)]
    avg = [mean(arr.values()) for arr in (depths, forced, bits)]
    row = N, screen, z, len(counts), len(primes), bound, *p, *c, *avg, *gaps
    saved = []
    if primes:
        n = min(primes, key=lambda m: (depths[m], m))
        saved = list(witness(N, screen, n, paths[n], counts))
    tests[N, screen, "prime"] = bool(primes)
    tests[N, screen, "limit"] = peak < 1_000_000
    if not screen:
        tests[N, "minimum"] = c[0] == 1
        tests[N, "means"] = p[2] > c[2]
        tests[N, "bits"] = avg[0] < avg[2]
        if N == 64:
            tests["five"] = p[0] == 5
            tests["bound"] = p[0] > bound
            tests["gap"] = gaps[0] > 0
            tests["chance"] = bool(saved) and saved[-1][-1] == 0
    elif N <= 24 or 31 <= N <= 49:
        tests[N, "only"] = not others
    else:
        tests[N, "one"] = len(others) == 1
        tests[N, "prime depths"] = p[:2] == (1, 1)
        tests[N, "reverse"] = c[2] > p[2]
    return row, saved, peak


def write(name, fields, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as stream:
        dest = csv.writer(stream, lineterminator="\n")
        dest.writerow(fields)
        dest.writerows(rows)
    print("416", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, depths, paths = {}, [], []
    maximum = 0
    for N in RANGES:
        for screen in (0, 1):
            row, saved, peak = run(N, screen, tests)
            depths.append(row)
            paths.extend(saved)
            maximum = max(maximum, peak)
    assert len(depths) == 30
    write("depths.csv", DEPTH, depths)
    write("witnesses.csv", PATH, paths)
    print("Most states", maximum)
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
