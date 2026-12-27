"""Compare exact cubic memory polynomials at every tick up to a full lap."""
from collections import Counter
import csv
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FACTORS = (3, 5, 7)


def masks(n):
    """Minimum integer in each rotation class, including the constant masks."""
    m = np.arange(1 << n)
    for j in range(1, n):
        m = m[m <= ((m >> j) | (m << (n-j)) % (1 << n))]
    return (m[:, None] >> np.arange(n)) & 1


def rotation(x):
    return min(np.roll(x, j).tobytes() for j in range(len(x)))


def diagonals(x):
    """Counts of a+b−2c modulo n. The DFT gives the diagonal products."""
    n = len(x)
    a = np.flatnonzero(x)
    counts = np.bincount(((a[:, None]+a) % n).ravel(), minlength=n)
    out = np.zeros(n, np.int64)
    for c in a:
        out += np.roll(counts, -2*c)
    assert out.sum() == len(a)**3
    return out


def column_tests(writer):
    def record(n, p, kind, x):
        codes = {diagonals(row).tobytes() for row in x}
        writer.writerow((n, p, kind, len(x), len({rotation(row) for row in x}),
                         len(set(x.sum(axis=1))), len(codes)))

    for n in (3, 5, 9, 15):
        record(n, 0, "all", masks(n))
    for p, q in ((5, 5), (5, 7), (7, 5), (7, 7)):
        x = (np.arange(1 << p)[:, None] >> (np.arange(p*q) % p)) & 1
        record(p*q, p, "periodic", x)
        partial = x[x[:, 0] == 0].copy()
        partial[:, 0] = 1
        record(p*q, p, "singleton", partial)


def families():
    for p, q, ell in product(FACTORS, repeat=3):
        for kind in ("main", "move", "spacing"):
            yield p, q, ell, kind
    for ell in FACTORS:
        yield 3, 3, ell, "sparse"


def build(p, q, ell, kind):
    m = p*q
    k = np.arange(m*ell)
    if kind == "sparse":
        x = np.vstack([k % 9 == b for b in (1, 7)])
    else:
        block, off = (k % m)//p, k % p
        b = ((block % 2 == 0) & (block < q-1) & (off > 0)) | (
             (block == q-2) & (off % 2 == 1))
        x = np.vstack([np.roll(b, j*p) for j in range(q)])
    points = np.arange(q)*p*(1 if kind == "spacing" else 2)
    if kind == "move":
        points[1] += m
    assert not x[:, points].any()
    x[:, points] = True
    return x.astype(np.int64)


def triples(x):
    """T[a,b] counts marked i with i−a and i−b both marked."""
    n = x.shape[1]
    tables = []
    for row in x:
        offsets = np.flatnonzero(row) - np.arange(n)[:, None]
        marks = row[offsets]
        tables.append(marks @ marks.T)
    return np.stack(tables)


def curves(tables):
    """Retain the previous cube shifted by three powers, then add lag-zero terms."""
    k, n, _ = tables.shape
    carry = np.zeros((k, 2*n-1), np.int64)
    curve = np.empty((k, 0), np.int64)
    for b in range(n):
        if b:
            carry[:, b] += 3*tables[:, 0, b]
            carry[:, 2*b] += 3*tables[:, b, b]
            carry[:, b+1:2*b] += 6*tables[:, 1:b, b]
        else:
            carry[:, 0] = tables[:, 0, 0]
        new = np.zeros((k, 3*b+1), np.int64)
        if b:
            new[:, 3:] = curve
        new[:, :2*b+1] += carry[:, :2*b+1]
        curve = new
        yield curve


def affine_rank(curve):
    """Exact elimination on the Gram matrix of differences.

    Each coefficient counts at most n³ choices of slot and two delays.
    The third delay is fixed by the degree. For n≤343 the Gram entries
    are bounded by (3n−2)n⁶ < 2⁶³. Use Python integers after that step.
    """
    d = curve[1:]-curve[0]
    g = (d @ d.T).tolist()
    rank = 0
    while g:
        if g[0][0]:
            rank += 1
            g = [[g[0][0]*v-row[0]*pivot for v, pivot in zip(row[1:], g[0][1:])]
                 for row in g[1:]]
        else:
            assert not any(g[0])
            g = [row[1:] for row in g[1:]]
    return rank


def half(delta, n, ticks):
    # r=1/2. Scale out the common power of two before dividing.
    num = 0
    for v in delta.tolist():
        num = 2*num+v
    return num/(n*(2**ticks-1)**3)


def study(index, args, samples, summary):
    p, q, ell, kind = args
    group = build(*args)
    size, n = group.shape
    assert n <= 343
    x, y = group[:2]
    portrait = triples(group)
    counts = len({rotation(row) for row in group})
    reflected = int(rotation(x[::-1]) == rotation(y))
    same_pairs = int(np.all(portrait[:, 0] == portrait[0, 0]))
    same_diag = int(len({diagonals(row).tobytes() for row in group}) == 1)
    a, b = (4, 6) if kind == "sparse" else (2, 2*p)
    first, second = portrait[:2, -a, -b]
    expected = None
    visible, distinct, ranks = [], [], []
    for t, curve in enumerate(curves(portrait), 1):
        delta = curve[0]-curve[1]
        tie = int(not delta.any())
        if not tie:
            visible.append(t)
        if t == 2*p+1 and kind in ("main", "sparse"):
            prediction = np.zeros_like(delta)
            if kind == "main":
                prediction[2*p+2:4*p:2] = 6
            else:
                prediction[8] = 6
            expected = int(np.array_equal(delta, prediction))
        freq = Counter(row.tobytes() for row in curve).values()
        distinct.append(len(freq))
        ranks.append(affine_rank(curve))
        samples.writerow((index, t, len(freq), sum(v == 1 for v in freq), max(freq),
                          ranks[-1], tie, max(abs(delta)), half(delta, n, t)))
    assert np.all(curve.sum(axis=1) == n*group.sum(axis=1)**3)
    summary.writerow((index, n, *args, size, counts, x.sum(), same_pairs, same_diag,
                      reflected, a, b, first, second, expected, min(visible, default=0),
                      max(visible, default=0), int(n not in visible), max(distinct),
                      distinct.index(max(distinct))+1, distinct[-1], max(ranks),
                      ranks.index(max(ranks))+1, ranks[-1]))


def output(file, header):
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(header.split())
    return writer


def main():
    with (HERE/"columns.csv").open("w", newline="") as f, \
         (HERE/"prefixes.csv").open("w", newline="") as g, \
         (HERE/"witnesses.csv").open("w", newline="") as h:
        tests = output(f, "n p kind masks rotations counts diagonals")
        samples = output(g, "id t distinct singletons largest rank tie max_delta half_delta")
        summary = output(h, "id n p q ell kind masks rotations marks pairs diagonals reflected "
                            "a b triple_x triple_y predicted first last full_tie "
                            "max_distinct first_max end_distinct max_rank first_rank end_rank")
        column_tests(tests)
        for i, args in enumerate(families()):
            study(i, args, samples, summary)
            if i % 9 == 8:
                print(f"100  checked {i+1} families", flush=True)


if __name__ == "__main__":
    main()
