"""352. Compare brightness arcs and free decisions at the launch marks."""
import csv
from fractions import Fraction as Q
from pathlib import Path


BASE = Path(__file__).resolve().parent


def length(root, exponent, shift):
    """Number of consecutive k with both counts in the given range."""
    limit = 2*root**exponent-shift
    lo, hi = root, 2*root
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**exponent < limit:
            lo = mid
        else:
            hi = mid
    assert lo**exponent < limit <= hi**exponent
    return hi-root


def counts(root, exponent, q, size):
    turns, tail = divmod(size, q)
    cells = [0]*q
    for j in range(q):
        cells[(root+j)**exponent % q] += turns+(j < tail)
    return cells


def score(cells, shift):
    size, q = sum(cells), len(cells)
    other = [cells[(i-shift) % q] for i in range(q)]
    best = 0
    for start in range(q):
        gain = 0
        for j in range(start, start+q):
            gain += cells[j % q]-other[j % q]
            best = max(best, gain)
    free = sum(map(max, cells, other))
    return Q(size+best, 2*size), Q(free, 2*size)


def compare(root, exponent, positions, best):
    b, shift = 1, 1
    while (shift*(b+1))**2 <= root:
        b += 1
        shift *= b
    assert shift**2 <= root < (shift*(b+1))**2
    assert root**exponent+shift < (root+1)**exponent
    size = length(root, exponent, shift)
    actual = {}
    for q in range(2, 32):
        actual[q] = score(counts(root, exponent, q, size), shift)
        period = score(counts(root, exponent, q, q), shift)
        positions.append((root, exponent, q, *actual[q], *period))
    first = next(q for q in actual if shift % q)
    winners = []
    for column in (0, 1):
        q = max(actual, key=lambda q: actual[q][column])
        winners.extend([q, actual[q][column]])
    pairs = length(root, exponent, 1)
    marks = counts(root, exponent, 4, pairs)
    quarter = Q(pairs+marks[0]-marks[3], 2*pairs)
    best.append((root, exponent, root**exponent, b, shift, size, first,
                 actual[first][0], *winners, pairs, quarter))


def save(name, header, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def run():
    positions, best = [], []
    for root in (2**8, 2**12, 2**16, 2**20):
        for exponent in (2, 3, 4):
            compare(root, exponent, positions, best)
    save("positions.csv", "K r q arc free period_arc period_free", positions, 360)
    save("best.csv", "K r N b M H first_q first_arc arc_q arc free_q free neighbors quarter",
         best, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
