"""Rebuild masks and add the oldest tap last, independently of obstructions.py."""
import csv
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(stem):
    with (HERE/(stem+".csv")).open() as f:
        yield from csv.DictReader(f)


def orbit(bits):
    w = bytes(np.asarray(bits, np.uint8))
    return min(w[k:]+w[:k] for k in range(len(w)))


def diagonal(x):
    # Ordinary polynomial products followed by wrapping the coefficients.
    n = len(x)
    reflected = x.copy()
    reflected[(-2*np.arange(n)) % n] = x
    v = np.convolve(np.convolve(x, x), reflected)
    result = np.pad(v, (0, 2)).reshape(3, n).sum(axis=0)
    assert result.sum() == x.sum()**3
    return result.tobytes()


def columns():
    jobs = {(n, 0, "all") for n in (3, 5, 9, 15)}
    jobs |= {(p*q, p, key) for p, q in product((5, 7), repeat=2)
             for key in ("periodic", "singleton")}
    for row in read("columns"):
        n, p, kind = int(row["n"]), int(row["p"]), row["kind"]
        jobs.remove((n, p, kind))
        if kind == "all":
            words = {orbit(bits) for bits in product((0, 1), repeat=n)}
            x = np.array([list(w) for w in words])
        else:
            bases = list(product((0, 1), repeat=p))
            if kind == "singleton":
                bases = [b for b in bases if not b[0]]
            x = np.tile(bases, (1, n//p))
            if kind == "singleton":
                x[:, 0] = 1
        sizes = len(x), len(set(map(orbit, x))), len(set(x.sum(axis=1))), len(set(map(diagonal, x)))
        assert sizes == tuple(int(row[k]) for k in ("masks", "rotations", "counts", "diagonals"))
        assert sizes[1] == sizes[-1]
    assert not jobs


def even():
    # For n <= 10 each coefficient is below 1024. Enumerate the uncentered
    # readings directly from all binary words, retaining both constants.
    for n, expected in zip((2, 4, 6, 8, 10), (3, 6, 14, 36, 108), strict=True):
        masks = {orbit(bits) for bits in product((0, 1), repeat=n)}
        codes = set()
        for x in masks:
            y = [sum(x[(i-j) % n] << (10*j) for j in range(n)) for i in range(n)]
            codes.add(sum(v**3 for v in y))
        assert len(masks) == len(codes) == expected


def masks(p, q, ell, kind):
    m, n = p*q, p*q*ell
    if kind == "sparse":
        return np.array([[int(j in (0, 6, 12) or j % 9 == b) for j in range(n)] for b in (1, 7)])
    points = set(range(0, 2*m, 2*p))
    if kind == "move":
        points.remove(2*p)
        points.add(2*p+m)
    if kind == "spacing":
        points = set(range(0, m, p))
    b = set(range((q-2)*p+1, (q-1)*p, 2))
    for start in range(0, (q-2)*p, 2*p):
        b.update(range(start+1, start+p))
    return np.array([[int(j in points or (j-s) % m in b) for j in range(n)]
                     for s in range(0, m, p)])


def forward(x):
    # Counts with positive offsets relative to each oldest marked tap.
    n = x.shape[1]
    tables = []
    for row in x:
        indices = (np.arange(n)[:, None]+np.flatnonzero(row)) % n
        hits = row[indices].astype(np.int32)
        tables.append(np.einsum("ij,kj->ik", hits, hits))
    return np.stack(tables)


def polynomials(table):
    k, n, _ = table.shape
    # Start at a marked oldest tap b. The other taps lie a,c positions
    # forward from there. Their total exponent is 3b−a−c.
    partial = np.zeros((k, 2*n-1), np.int64)
    cube = np.zeros((k, 3*n-2), np.int64)
    partial[:, 0] = table[:, 0, 0]
    for b in range(n):
        if b:
            partial[:, b:2*b+1] += 6*table[:, b, :b+1]
            partial[:, b] -= 3*table[:, b, 0]
            partial[:, 2*b] -= 3*table[:, b, b]
        cube[:, b:3*b+1] += partial[:, 2*b::-1]
        yield cube[:, :3*b+1]


def direct(x):
    # At these sizes a 32-bit digit holds each coefficient of the sum
    # of cubes. Cubing packed words is exact polynomial multiplication.
    n = len(x)
    assert n**3 < 2**32
    word = int.from_bytes(x[(-np.arange(n)) % n].astype("<u4").tobytes(), "little")
    mask = (1 << (32*n))-1
    total = 0
    for j in range(n):
        total += word**3
        word = ((word << 32) & mask) + int(x[(j+1) % n])
    return np.frombuffer(total.to_bytes(4*(3*n-2), "little"), dtype="<u4")


def half(a, b, t):
    # Horner at 2 on the raw mask, in the direction of the physical update.
    values = (sum(y*y*y for y in row) for row in a)
    gap = (next(values)-next(values))/(len(a[0])*(2**t-1)**3)
    for j, x in enumerate(b):
        old = a[j]
        a[j] = [(v << t)+prev for v, prev in zip(x, [old[-1]]+old[:-1], strict=True)]
    return gap


def verify(index, row, keys, prefixes):
    p, q, ell, kind = int(row["p"]), int(row["q"]), int(row["ell"]), row["kind"]
    keys.remove((p, q, ell, kind))
    x = masks(p, q, ell, kind)
    k, n = x.shape
    assert (index, n, k) == tuple(int(row[f]) for f in ("id", "n", "masks"))
    assert len(set(map(orbit, x))) == int(row["rotations"])
    assert np.all(x.sum(axis=1) == int(row["marks"]))
    assert int(orbit(x[0][::-1]) == orbit(x[1])) == int(row["reflected"])
    portrait = forward(x)
    assert np.all(portrait[:, 0] == portrait[0, 0]) and row["pairs"] == "1"
    assert len(set(map(diagonal, x))) == 1 and row["diagonals"] == "1"
    a, b = int(row["a"]), int(row["b"])
    assert (a, b) == (4 if kind == "sparse" else 2, 2*p)
    assert tuple(portrait[:2, a, b]) == (int(row["triple_x"]), int(row["triple_y"]))

    ranks, distinct, differences = [], [], []
    bits = x[:2].tolist()
    state = bits.copy()
    for t, coeff in enumerate(polynomials(portrait), 1):
        sample = next(prefixes)
        assert (index, t) == (int(sample["id"]), int(sample["t"]))
        delta = coeff[0]-coeff[1]
        tie = not delta.any()
        if not tie:
            differences.append(t)
        assert int(tie) == int(sample["tie"])
        assert max(abs(delta)) == int(sample["max_delta"])
        assert half(state, bits, t) == float(sample["half_delta"])
        if t == 2*p+1 and kind in ("main", "sparse"):
            offsets = [4] if kind == "sparse" else list(range(2, 2*p, 2))
            expected = {4*p-j: 6 for j in offsets}
            assert dict(zip(np.flatnonzero(delta), delta[delta != 0], strict=True)) == expected
            assert row["predicted"] == "1"
        if t == n:
            for j in range(2):
                assert np.array_equal(coeff[j], direct(x[j]))
        freq = Counter(map(bytes, coeff)).values()
        distinct.append(len(freq))
        counts = len(freq), sum(v == 1 for v in freq), max(freq)
        assert counts == tuple(int(sample[f]) for f in ("distinct", "singletons", "largest"))
        # Compare direct singular-value rank with the saved exact elimination.
        ranks.append(int(np.linalg.matrix_rank(coeff[1:]-coeff[:1])))
        assert ranks[-1] == int(sample["rank"])

    lo, hi = min(differences, default=0), max(differences, default=0)
    assert (lo, hi, int(hi != n)) == tuple(int(row[f]) for f in ("first", "last", "full_tie"))
    for values, fields in ((ranks, ("max_rank", "first_rank", "end_rank")),
                           (distinct, ("max_distinct", "first_max", "end_distinct"))):
        assert (max(values), values.index(max(values))+1, values[-1]) == tuple(int(row[k]) for k in fields)
    if kind in ("main", "sparse"):
        assert (lo, hi < n) == (2*p+1, True)
        assert int(row["triple_x"])-int(row["triple_y"]) == 1
        assert int(row["rotations"]) == k and row["reflected"] == "0"
    else:
        assert not row["predicted"]
    if kind == "sparse" and n == 27:
        assert set(range(1, 28))-set(differences) == {1, 2, 3, 4, 5, 6, 9, 18, 26, 27}
    return n


def check():
    columns()
    even()
    sizes = (3, 5, 7)
    keys = set(product(sizes, sizes, sizes, ("main", "move", "spacing")))
    keys.update((3, 3, ell, "sparse") for ell in sizes)
    prefixes = read("prefixes")
    count = sum(verify(i, row, keys, prefixes) for i, row in enumerate(read("witnesses")))
    assert not keys and next(prefixes, None) is None
    print(f"100  Verified 84 families and {count} prefix comparisons.")


if __name__ == "__main__":
    check()
