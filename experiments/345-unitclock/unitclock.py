"""345. Exact phase relations on shared circles and finite integer ticks."""
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
TICKS = 1 << 17
BITS = 128


def shared_lists():
    yield "first", (2, 38), (1, 17)
    counts, multipliers = [1, 7], [1, 5]
    for length in range(2, 9):
        counts.append(6*counts[-1]-counts[-2])
        multipliers.append(6*multipliers[-1]-multipliers[-2])
        yield "chain", tuple(counts[1:]), tuple(multipliers[1:])


def values(word, r):
    """Enumerate the possible right sides at width 1/8, doubled to integers."""
    edge = r[0]+r[1]
    different = word[0] != word[1]
    first = [s for s in range(-edge, edge+1)
             if 4*abs(s) < edge and s % 2 == different]
    interiors = [(-1, 1) if a != b else (0,) for a, b in zip(word, word[2:])]
    minimum = Q(1)
    density = Q(0)
    for f, *others in product(first, *interiors):
        # p stores 2*r[0] times the particular solution. The free change is r*v.
        p = [0, -f]
        for g in others:
            p.append(6*p[-1]-p[-2]-r[0]*g)
        width = max(Q(abs(r[i]*p[j]-r[j]*p[i]), 2*r[0]*(r[i]+r[j]))
                    for j in range(1, len(r)) for i in range(j))
        minimum = min(minimum, width)
        if width < Q(1, 8):
            lower = max(Q(-r[0]-4*x, 8*r[0]*k) for x, k in zip(p, r))
            upper = min(Q(r[0]-4*x, 8*r[0]*k) for x, k in zip(p, r))
            assert lower < upper
            density += upper-lower
    assert 0 <= minimum and 128*minimum**2 < 1
    assert 0 < density <= Q(1, 4)
    return minimum, density


def patterns():
    for name, counts, multipliers in shared_lists():
        d = 5 if name == "first" else 2
        assert all(n*n+1 == d*k*k for n, k in zip(counts, multipliers))
        for bits in product("01", repeat=len(counts)):
            word = "".join(bits)
            yield (name, len(counts), counts[-1], word, *values(word, multipliers))


def labels(n):
    """One byte per tick. The value 2 means neither target arc was hit."""
    root = isqrt((n*n+1) << (2*BITS))
    assert root*root < (n*n+1) << (2*BITS) < (root+1)**2
    lookup = (0, 2, 2, 1, 1, 2, 2, 0)
    answers = bytearray(TICKS)
    for t in range(1, TICKS):
        lower = (16*t*root) >> BITS
        upper = (16*t*(root+1)) >> BITS
        if lower != upper:
            raise ArithmeticError(f"Open tick comparison for count {n} at {t}")
        answers[t] = lookup[lower % 8]
    return answers


def ticks(fractions):
    lists = [("range", tuple(range(2, end+1))) for end in (7, 9)]
    lists.extend((name, ns) for name, ns, _ in shared_lists() if len(ns) <= 5)
    columns = {n: labels(n) for n in sorted({n for _, ns in lists for n in ns})}
    for name, counts in lists:
        length = len(counts)
        first = [""]*(1 << length)
        hits = [0]*(1 << length)
        for t, row in enumerate(zip(*(columns[n] for n in counts))):
            if 2 in row:
                continue
            index = 0
            for bit in row:
                index = 2*index+bit
            if hits[index] == 0:
                first[index] = t
            hits[index] += 1
        assert first[0] == 0
        for i, count in enumerate(hits):
            word = format(i, f"0{length}b")
            key = name, length, counts[-1], word
            density = Q(1, 4**length) if name == "range" else fractions[key]
            yield (*key, first[i], count, density)


def save(filename, header, rows, size):
    assert len(rows) == size
    with (HERE/filename).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def run():
    rows = list(patterns())
    fractions = {row[:4]: row[-1] for row in rows}
    times = list(ticks(fractions))
    save("patterns.csv", "list length last word minimum fraction", rows, 512)
    save("ticks.csv", "list length last word first hits fraction", times, 384)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
