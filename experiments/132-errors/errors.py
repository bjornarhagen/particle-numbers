"""Challenge exact identification from shuffled binary readings. Use python run.py 132."""
from collections import Counter, defaultdict
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
SMALL = range(6, 20)
LARGE = (20, 21, 24, 27, 31, 64, 97, 137)
DIST = ("n k orbits d0 d1 d2 d3 equal_marks equal_lags "
        "example0 example1 example2 example3 minimum prediction")
CTRL = ("n k kind X Y equal_lags distance prediction next_distance "
        "mid_from_X mid_from_Y midway")


def rotations(x, n):
    doubled = x | (x << n)
    mask = (1 << n) - 1
    return [(doubled >> j) & mask for j in range(n)]


def reads(x, n, k):
    mask = (1 << k) - 1
    return sorted(u & mask for u in rotations(x, n))


def lags(x, n):
    return tuple((x & u).bit_count() for u in rotations(x, n))


def representatives(n):
    # A least nonzero rotation must be odd.
    yield 0
    covered = 1
    for x in range(1, 1 << n, 2):
        ring = rotations(x, n)
        if x == min(ring):
            covered += len(set(ring))
            yield x
    assert covered == 1 << n


def short_distance(a, b):
    """Equal-size sorted lists. Return 4 for any distance of four or more."""
    n = len(a)
    i = j = skipped = 0
    while i < n and j < n:
        if a[i] == b[j]:
            i += 1
            j += 1
        elif a[i] < b[j]:
            skipped += 1
            if skipped == 4:
                return 4
            i += 1
        else:
            j += 1
    return min(4, skipped + n - i)


def small(n):
    k = 2*n//3
    by_word = defaultdict(set)
    hist = {}
    counts, examples = [0]*4, [None]*4
    marks = pairs = 0
    for x in representatives(n):
        a = reads(x, n, k)
        # Each group of four occurrences needs at least one match.
        # Any of its words may give that match. The filter is necessary only.
        candidates = None
        for i in range(0, n-3, 4):
            group = set().union(*(by_word[w] for w in a[i:i+4]))
            if candidates is None:
                candidates = group
            else:
                candidates &= group
            if not candidates:
                break
        for y in candidates:
            d = short_distance(a, hist[y])
            if d < 4:
                counts[d] += 1
                if examples[d] is None or (y, x) < examples[d]:
                    examples[d] = y, x
                marks += x.bit_count() == y.bit_count()
                pairs += lags(x, n) == lags(y, n)
        hist[x] = a
        for w in set(a):
            by_word[w].add(x)
    witness = ["" if pair is None else "%d %d" % pair for pair in examples]
    # Also compute a known upper bound in case no pair survives.
    u, v = reflected(n, k)
    bound = measure(Counter(reads(u, n, k)), Counter(reads(v, n, k)))
    minimum = min([bound] + [d for d in range(4) if counts[d]])
    return (n, k, len(hist), *counts, marks, pairs, *witness, minimum, min(4, 2*k-n))


def reflected(n, k):
    xs = (0, n//3-1, k-1)
    return (sum(1 << i for i in xs), sum(1 << (-i % n) for i in xs))


def measure(x, y):
    return sum((x-y).values())


def control(n, k, kind, x, y, prediction):
    left, right = Counter(reads(x, n, k)), Counter(reads(y, n, k))
    gap = measure(left, right)
    middle = (list((left & right).elements()) +
              sorted((left-right).elements())[:gap//2] +
              sorted((right-left).elements())[:gap-gap//2])
    assert len(middle) == n and min(rotations(x, n)) != min(rotations(y, n))
    new = Counter(middle)
    after = ""
    if kind == "stall":
        after = measure(Counter(reads(x, n, k+1)), Counter(reads(y, n, k+1)))
    return (n, k, kind, x, y, int(lags(x, n) == lags(y, n)), gap, prediction, after,
            measure(left, new), measure(right, new), " ".join(map(str, sorted(middle))))


def controls(n):
    k, m = 2*n//3, n//2
    x, y = (1 << m)-1, (1 << (m+1))-1
    yield control(n, k, "run", x, y, 2*k-n)
    yield control(n, k, "mirror", *reflected(n, k), 4)
    if n % 2 == 0:
        yield control(n, m-1, "stall", x, y, 1)


def save(name, fields, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__ == "__main__":
    save("distances.csv", DIST, map(small, SMALL))
    save("controls.csv", CTRL, (r for n in (*SMALL, *LARGE) for r in controls(n)))
