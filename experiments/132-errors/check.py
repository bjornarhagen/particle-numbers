"""Independent checks with frequency-ranked word occurrences and binary necklaces."""
from collections import Counter, defaultdict
import csv
from itertools import chain
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def table(filename):
    with (HERE / filename).open() as f:
        return list(csv.DictReader(f))


def necklaces(n):
    # Prefix extension in most significant bit first order.
    a = [0]*(n+1)
    def visit(pos, period):
        if pos > n:
            if n % period == 0:
                word = sum(a[j] << (n-j) for j in range(1, n+1))
                yield word, period
            return
        low = a[pos-period]
        for bit in range(low, 2):
            a[pos] = bit
            yield from visit(pos+1, period if bit == low else pos)
    yield from visit(1, 1)


def words(x, n, k):
    value = x % (1 << k)
    result = []
    for i in range(n):
        result.append(value)
        value = (value >> 1) | (((x >> ((i+k) % n)) & 1) << (k-1))
    return result


def token_set(x, n, k):
    # Give copies of one word ranks 0,1,... . Ordinary set intersection
    # of (word,rank) tokens now counts multiset intersections exactly.
    return {n*w+j for w, m in Counter(words(x, n, k)).items() for j in range(m)}


def lags(x, n):
    marks = [i for i in range(n) if x >> i & 1]
    return Counter((i-j) % n for i in marks for j in marks)


def verify_small(row, n):
    k = 2*n//3
    periods = dict(necklaces(n))
    assert sum(periods.values()) == 1 << n
    assert (n, k, len(periods)) == tuple(int(row[c]) for c in ("n", "k", "orbits"))
    packets = {}
    entries = defaultdict(list)
    for x, period in periods.items():
        ring = words(x, n, n)
        assert min(ring) == x and len(set(ring)) == period
        data = token_set(x, n, k)
        assert len(data) == n
        packets[x] = data
        for word in data:
            entries[word].append(x)
    counts = Counter()
    equal_marks = equal_lags = 0
    examples = {}
    length = min(n, 7)
    for x, data in packets.items():
        # Distance <=3 implies that at least length-3 of the least
        # frequent tokens occur in the other necklace. Rank copies too.
        rare = sorted(data, key=lambda w:len(entries[w]))[:length]
        candidates = Counter(chain.from_iterable(entries[w] for w in rare))
        for y, found in candidates.items():
            if y > x and found >= length-3:
                d = n - len(data & packets[y])
                if d <= 3:
                    counts[d] += 1
                    examples[d] = min(examples.get(d, (x,y)), (x,y))
                    equal_marks += x.bit_count() == y.bit_count()
                    equal_lags += lags(x, n) == lags(y, n)
    for d in range(4):
        assert counts[d] == int(row[f"d{d}"])
        assert examples.get(d, ()) == tuple(map(int, row[f"example{d}"].split()))
    assert equal_lags == int(row["equal_lags"]) == 0
    assert equal_marks == int(row["equal_marks"])
    # The mirror control supplies the upper bound four.
    minimum = min(counts, default=4)
    assert minimum == int(row["minimum"]) == int(row["prediction"]) == min(4, 2*k-n)
    if "--details" in sys.argv:
        print(n, len(periods), [counts[d] for d in range(4)], equal_marks, minimum)


def distance(a, b):
    assert sum(a.values()) == sum(b.values())
    return sum(abs(a[w]-b[w]) for w in a.keys() | b.keys()) // 2


def verify_control(row, n, kind):
    assert kind == row["kind"] and n == int(row["n"])
    p, b = divmod(n, 3)
    k = n//2-1 if kind == "stall" else 2*n//3
    if kind == "mirror":
        gaps = ((p-1,p,p+1), (p-1,p,p+2), (p-1,p+1,p+2))[b]
        x = 1 + (1 << gaps[0]) + (1 << (n-gaps[2]))
        y = 1 + (1 << gaps[2]) + (1 << (n-gaps[0]))
        expected = 4
    else:
        x = sum(2**j for j in range(n//2))
        y = 2*x+1
        expected = 1 if kind == "stall" else 2*k-n
    assert (x,y,k) == tuple(int(row[c]) for c in ("X","Y","k"))
    assert y not in words(x, n, n)
    assert (lags(x, n) == lags(y, n)) == int(row["equal_lags"]) == (kind == "mirror")
    left, right = (Counter(words(z, n, k)) for z in (x, y))
    d = distance(left, right)
    assert expected == d == int(row["distance"]) == int(row["prediction"])
    midway = list(map(int, row["midway"].split()))
    assert len(midway) == n and midway == sorted(midway)
    assert all(0 <= v < (1 << k) for v in midway)
    middle = Counter(midway)
    assert distance(middle, left) == int(row["mid_from_X"]) == (d+1)//2
    assert distance(middle, right) == int(row["mid_from_Y"]) == d//2
    if kind == "stall":
        assert distance(*(Counter(words(z, n, k+1)) for z in (x,y))) == int(row["next_distance"]) == 1
    else:
        assert row["next_distance"] == ""


def verify():
    lengths = list(range(6,20))
    controls = table("controls.csv")
    keys = [(n, kind) for n in lengths + [20,21,24,27,31,64,97,137]
            for kind in ("run","mirror","stall") if kind != "stall" or n % 2 == 0]
    for row, (n,kind) in zip(controls, keys, strict=True):
        verify_control(row, n, kind)
    for row, n in zip(table("distances.csv"), lengths, strict=True):
        verify_small(row, n)
    print(f"132  Verified all binary rings at {len(lengths)} sizes and {len(keys)} controls")


if __name__ == "__main__":
    verify()
