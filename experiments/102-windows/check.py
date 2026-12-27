"""Independent exact checks using the evolving memory and window histograms."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
FIELDS = "word cube folded half golden equal".split()


def rows(name):
    with (HERE / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def representatives(n):
    # Extend each periodic prefix with its next repeated bit or a larger one.
    a = [0]*(n + 1)

    def extend(k, p):
        if k > n:
            if n % p == 0 and p > 1:
                yield tuple(n-i for i in range(1, n+1) if a[i])
            return
        a[k] = a[k-p]
        yield from extend(k+1, p)
        if not a[k-p]:
            a[k] = 1
            yield from extend(k+1, k)

    yield from extend(1, 1)


def separations(n, a):
    counts = [0]*n
    for i in a:
        for j in a:
            counts[j-i] += 1
    return tuple(counts)


def reflected(n, a, b):
    target = set(b)
    return any({(a[0]+i-j) % n for j in a} == target for i in b)


def readings(n, positions, horizon, bits):
    # Base 2^bits exceeds n³. At fixed degree the first two delays and the
    # ending slot fix the third delay. Thus there are no digit carries.
    x = [0]*n
    for i in positions:
        x[i] = 1
    state = [0]*n
    words = [0]*n
    results = []
    for _ in range(horizon):
        state = [(state[i-1] << bits) + v for i, v in enumerate(x)]
        words = [(words[i-1] << 1) + v for i, v in enumerate(x)]
        results.append((sum(s*s*s for s in state), sorted(v for v in words if v)))
    return results


def unpack(p, degree, bits):
    # The signed difference of two coefficients has magnitude at most n³.
    half = 1 << (bits-1)
    result = []
    for _ in range(degree+1):
        z = ((p + half) & (2*half-1)) - half
        p = (p-z) >> bits
        result.append(z)
    assert not p
    return result


def onset(x, y, bits):
    times = [0]*6
    prev = older = 0
    r3 = 1 << (3*bits)
    first = []
    for w, ((m, words), (h, others)) in enumerate(zip(x, y, strict=True)):
        if not times[0] and words != others:
            times[0] = w+1
        gap = m-h
        q = gap - (1+r3)*prev + r3*older
        older, prev = prev, gap
        if not gap:
            continue
        if not times[1]:
            times[1] = w+1
            # Terms at the very first difference have to touch both ends.
            assert q == gap
            first = unpack(q, 3*w, bits)
            assert not any(first[:w+1] + first[2*w:])
            assert all(k % 6 == 0 for k in first)
            first = [k//6 for k in first[w+1:2*w][::-1]]
        if all(times[2:]):
            break
        p = unpack(gap, 3*w, bits)
        if not times[2] and any(v + u for v, u in zip(p, reversed(p))):
            times[2] = w+1
        if not times[3] and sum(v << (3*w-i) for i, v in enumerate(p)):
            times[3] = w+1
        if not times[4]:
            # Horner substitution in Z[g] with g²=1−g.
            a = b = 0
            for c in reversed(p):
                a, b = b+c, a-b
            if a or b:
                times[4] = w+1
        if not times[5] and sum(p):
            times[5] = w+1
    assert times[0] and (not times[1] or times[0] <= times[1])
    return times, first


def offsets(n, a, b, width):
    def counts(p):
        q = set(p)
        ends = [i for i in p if (i+width) % n in q]
        return [sum((i+j) % n in q for i in ends) for j in range(1, width)]
    return [u-v for u, v in zip(counts(a), counts(b))]


def contrasts(n, a, b, t):
    z = Counter()
    for p, sign in ((a, 1), (b, -1)):
        q = set(p)
        for i in p:
            if (i+t-1) % n in q:
                z[sum(1 << j for j in range(t-2) if (i+j+1) % n in q)] += sign
    return {k: v for k, v in z.items() if v}


def small_cases():
    counts = Counter()
    examples = {}
    for n in range(3, 20):
        bits = (2*n**3).bit_length()
        same = defaultdict(list)
        for a in representatives(n):
            same[separations(n, a)].append(a)
        for group in same.values():
            if len(group) < 2:
                continue
            signals = {a: readings(n, a, n, bits) for a in group}
            for a, b in combinations(group, 2):
                m = int(reflected(n, a, b))
                times, d = onset(signals[a], signals[b], bits)
                counts[(n, m, *times)] += 1
                x, y = (sum(1 << i for i in p) for p in (a, b))
                assert x < y
                word, cubic = times[:2]
                if cubic:
                    assert d == offsets(n, a, b, cubic-1)
                else:
                    assert not any(any(offsets(n, a, b, k)) for k in range(2, n))
                for j in range(1, 6 if cubic else 2):
                    t = times[j]
                    if t == (word if j == 1 else cubic):
                        continue
                    label = FIELDS[j]+("_late" if t else "_tie")
                    key = (n, label)
                    if key not in examples or (x, y) < examples[key][:2]:
                        examples[key] = (x, y, m, times, d, contrasts(n, a, b, word))
    actual = rows("onsets")
    assert len(actual) == len(counts)
    assert counts == {tuple(int(row[f]) for f in ["n", "mirror", *FIELDS]):
                      int(row["pairs"]) for row in actual}
    for row in rows("witnesses"):
        data = examples.pop((int(row["n"]), row["type"]))
        assert data[:3] == tuple(int(row[k]) for k in ("x", "y", "mirror"))
        assert data[3] == [int(row[k]) for k in FIELDS]
        assert data[4] == list(map(int, row["differences"].split()))
        assert data[5] == {int(u): int(v) for u, v in
                           (s.split("=") for s in row["endpoint"].split())}
    assert not examples
    return sum(counts.values())


def arguments():
    a, b = (0, 1, 6, 10, 12, 19), (0, 6, 7, 12, 16, 25)
    for name, values in (("spacing", [1, 2, 3, 4, 6, 9, 12]),
                         ("relabel", [j for j in range(27) if gcd(j, 27) == 1]),
                         ("shift", range(1, 7))):
        for d in values:
            n = 27*d if name == "spacing" else 27
            u, v = (1, d) if name == "shift" else (d, 0)
            p, q = [tuple((u*j+v) % n for j in m) for m in (a, b)]
            yield name, d, n, p, q, 6*d+1 if name == "spacing" else n
    for d in [6, 7, 8, 9, 11, 13, 17, 23, 31, 43, 61]:
        values = (0, 2, 3, 4, 6, 1, 5, 7)
        p, q = [tuple(i*d+j for i, v in enumerate(values)
                      for j in range(4) if (v | ((v.bit_count()+s) % 2 << 3)) >> j & 1)
                for s in [1, 0]]
        yield "parity", d, 8*d, p, q, d-1
    for width in [5, 7, 11, 17, 29]:
        words = [tuple(j for j in range(5) if w >> j & 1) for w in range(32)
                 if not w & (1 << (3-2*(w.bit_count()%2)))]
        for k in [(0, 3, 4), (0,), (0, 4)]:
            words.remove(k)
        blocks = [(0, 3, 4), (0,), *sorted(words), (0, 4)]
        start = 0
        motif = []
        for i, block in enumerate(blocks):
            motif += [start+j for j in block]
            start += width + (4 if i == 0 else 6)
        d = motif[-1]
        e = 2*d+1
        p = [u+j for u in (0, e, 3*e) for j in motif]
        q = [u+d-j for u in (0, e, 3*e) for j in motif]
        n = 6*e
        yield "padded", width, n, p, q, width+2
        n += 1
        while any(n % k == 0 for k in range(2, n//2+1)):
            n += 1
        yield "prime", width, n, p, q, width+2


def controls():
    count = 0
    for row, (name, p, n, a, b, t) in zip(rows("controls"), arguments(), strict=True):
        assert (row["name"], int(row["parameter"])) == (name, p)
        assert (int(row["n"]), int(row["through"]), int(row["marks"])) == (n, t, len(a))
        assert separations(n, a) == separations(n, b)
        assert not reflected(n, a, b) and int(row["mirror"]) == 0
        bits = (2*n**3).bit_length()
        times, coeff = onset(readings(n, a, t, bits), readings(n, b, t, bits), bits)
        assert times == [int(row[k]) for k in FIELDS]
        assert coeff == list(map(int, row["differences"].split()))
        assert coeff == offsets(n, a, b, times[1]-1)
        if name in ("shift", "spacing"):
            d = p if name == "spacing" else 1
            assert times[:2] == [6*d+1]*2
            assert coeff == [int(j == 4*d) for j in range(1, 6*d)]
        if name == "parity":
            assert times == [4] + [p-1]*5
            assert coeff == [2]+[0]*(p-4)
        if name in ("padded", "prime"):
            assert times == [5, p+2, 0, p+2, p+2, 0]
            assert coeff == [3]+[0]*(p-2)+[-3]
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    print("102  Checked cubic histories for", small_cases(), "matched pairs and",
          controls(), "geometric controls")
