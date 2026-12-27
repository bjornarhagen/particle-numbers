"""First distinguishing tick from the two ends of each window."""
import csv
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
TIMES = "word cube folded half golden equal"
EXAMPLES = "n type x y mirror " + TIMES + " endpoint differences"
CONTROL = "name parameter n marks through mirror " + TIMES + " differences"


def mask(indices):
    return sum(1 << i for i in indices)


def active(n, x):
    return [i for i in range(n) if x >> i & 1]


def shifted(n, x, d):
    return (x >> d) | ((x & ((1 << d) - 1)) << (n - d))


def rotations(n):
    # A nonconstant least rotation ends in 1 at bit zero.
    for x in range(1, 1 << (n - 1), 2):
        if all(shifted(n, x, j) >= x for j in range(1, n)):
            yield x


def pairs(n, x):
    return tuple((x & shifted(n, x, j)).bit_count() for j in range(n // 2 + 1))


def mirrors(n, x, y):
    z = mask((-j) % n for j in active(n, x))
    return any(shifted(n, z, j) == y for j in active(n, z)) if y & 1 else any(
        shifted(n, z, j) == y for j in range(n))


def distinct_words(n, x, y, through):
    # Find the first unequal histogram. Extend a code by one bit per step.
    a = [shifted(n, x, j) for j in range(n)]
    b = [shifted(n, y, j) for j in range(n)]
    for t in range(1, through + 1):
        low = (1 << t) - 1
        if sorted(i & low for i in a) != sorted(i & low for i in b):
            return t
    return 0


def endpoints(n, x, y, t):
    # Interior words are packed with their first character at the low bit.
    out = Counter()
    for m, sign in ((x, 1), (y, -1)):
        for j in active(n, m):
            z = shifted(n, m, j) & ((1 << t) - 1)
            if z >> (t - 1):
                out[(z >> 1) & ((1 << (t - 2)) - 1)] += sign
    delta = {s: c for s, c in out.items() if c}
    assert delta and sum(delta.values()) == 0
    return delta


@lru_cache(None)
def powers(count):
    # golden^(-j) = a + b golden, since golden^(-1) = 1 + golden.
    terms = []
    a, b = 1, 0
    for _ in range(count):
        a, b = a + b, a
        terms.append((a, b))
    return terms


def distinguish(n, x, y, through):
    word = distinct_words(n, x, y, through)
    assert word >= 3
    contrast = endpoints(n, x, y, word)
    first = ()
    cube = folded = half = golden = equal = 0
    a = [shifted(n, x, j) for j in range(through)]
    b = [shifted(n, y, j) for j in range(through)]
    for w in range(1, through):
        xx, yy = x & a[w], y & b[w]
        assert xx.bit_count() == yy.bit_count()
        d = tuple((xx & a[j]).bit_count() - (yy & b[j]).bit_count()
                  for j in range(1, w))
        if w + 1 == word:
            assert d == tuple(sum(c for s, c in contrast.items() if s >> j & 1)
                              for j in range(w - 1))
        if not any(d):
            continue
        if not cube:
            first, cube = d, w + 1
        if not folded and any(v + u for v, u in zip(d, reversed(d))):
            folded = w + 1
        if not equal and sum(d):
            equal = w + 1
        if not half and sum(c << j for j, c in enumerate(d)):
            half = w + 1
        if not golden and any(sum(c * p[k] for c, p in zip(d, powers(len(d))))
                              for k in (0, 1)):
            golden = w + 1
        if folded and equal and half and golden:
            break
    assert not cube or word <= cube
    return (word, cube, folded, half, golden, equal), contrast, first


def pack(xs):
    return " ".join(map(str, xs))


def types(times):
    word, cube, *rest = times
    if not cube:
        yield "cube_tie"
    else:
        if cube > word:
            yield "cube_late"
        for name, t in zip(TIMES.split()[2:], rest):
            if t != cube:
                yield name + ("_late" if t else "_tie")


def sweep(n, onsets, witnesses):
    grouped = defaultdict(list)
    for x in rotations(n):
        grouped[pairs(n, x)].append(x)
    seen = set()
    counts = Counter()
    for x, y in sorted(pair for group in grouped.values() for pair in combinations(group, 2)):
        mirror = int(mirrors(n, x, y))
        times, delta, d = distinguish(n, x, y, n)
        counts[(mirror, *times)] += 1
        for reason in types(times):
            if reason not in seen:
                seen.add(reason)
                contrasts = pack(f"{s}={delta[s]}" for s in sorted(delta))
                witnesses.writerow((n, reason, x, y, mirror, *times, contrasts, pack(d)))
    for key, count in sorted(counts.items()):
        onsets.writerow((n, *key, count))
    print(n, "slots,", sum(counts.values()), "matched pairs", flush=True)


def parity(b):
    rows = ("000", "010", "110", "001", "011", "100", "101", "111")
    fixed = mask(i*b + j for i, row in enumerate(rows) for j, c in enumerate(row)
                 if c == "1")
    even = mask(i*b + 3 for i in range(0, 8, 2))
    return fixed | even, fixed | (even << b)


def motif(length):
    subsets = [s for group, odd in (((0, 1, 2, 4), 0), ((0, 2, 3, 4), 1))
               for size in range(odd, 5, 2) for s in combinations(group, size)]
    left, right = [(0, 3, 4), (0,)], [(0, 4)]
    blocks = left + sorted(s for s in subsets if s not in left + right) + right
    assert len(blocks) == 16
    points = [i*(length + 6) - 2*bool(i) + j
              for i, block in enumerate(blocks) for j in block]
    d = max(points)
    e = 2*d + 1
    starts = [0, e, 3*e]
    return (6*e, mask(i + j for i in starts for j in points),
            mask(i + d - j for i in starts for j in points))


def controls():
    x, y = (0, 1, 6, 10, 12, 19), (0, 6, 7, 12, 16, 25)
    for d in (1, 2, 3, 4, 6, 9, 12):
        yield "spacing", d, 27*d, mask(d*i for i in x), mask(d*i for i in y), 6*d+1
    for m in range(1, 27):
        if gcd(m, 27) == 1:
            yield "relabel", m, 27, mask(m*i%27 for i in x), mask(m*i%27 for i in y), 27
    for k in range(1, 7):
        yield "shift", k, 27, mask((i+k)%27 for i in x), mask((i+k)%27 for i in y), 27
    for b in (6, 7, 8, 9, 11, 13, 17, 23, 31, 43, 61):
        yield "parity", b, 8*b, *parity(b), b-1
    for length in (5, 7, 11, 17, 29):
        n, a, b = motif(length)
        prime = n + 1
        while any(prime % i == 0 for i in range(2, isqrt(prime) + 1)):
            prime += 2
        yield "padded", length, n, a, b, length+2
        yield "prime", length, prime, a, b, length+2


def main():
    with (HERE/"onsets.csv").open("w", newline="") as a, \
         (HERE/"witnesses.csv").open("w", newline="") as b, \
         (HERE/"controls.csv").open("w", newline="") as c:
        onsets, witnesses, checks = (csv.writer(f, lineterminator="\n") for f in (a, b, c))
        onsets.writerow(("n mirror " + TIMES + " pairs").split())
        witnesses.writerow(EXAMPLES.split())
        checks.writerow(CONTROL.split())
        for n in range(3, 20):
            sweep(n, onsets, witnesses)
        for name, p, n, x, y, horizon in controls():
            assert pairs(n, x) == pairs(n, y)
            times, _, d = distinguish(n, x, y, horizon)
            checks.writerow((name, p, n, x.bit_count(), horizon, int(mirrors(n, x, y)),
                             *times, pack(d)))


if __name__ == "__main__":
    main()
