"""356. Place pairs in intervals and check the measured angle by squaring."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def location(n, start, count):
    return ((n-start+1)*count-1)//start


def split(start, count, roots, offset):
    powers, shifts = [0]*count, [0]*count
    broken = isolated = 0
    tail = [0, 0]
    for root in roots:
        x = location(root*root, start, count)
        y = location(root*root+offset, start, count)
        powers[x] += 1
        shifts[y] += 1
        broken += x != y
        # One occupied count in each of the first count-1 chosen
        # intervals, and all remaining counts in the last one.
        for label in (0, 1):
            if isolated < count-1:
                isolated += 1
            else:
                tail[label] += 1
    size = 2*len(roots)
    assert isolated == count-1 and sum(tail)+isolated == size
    return broken, Q(sum(map(max, powers, shifts)), size), Q(isolated+max(tail), size)


def compare(n, a, b):
    """Sign of n - sqrt(a) - sqrt(b), including possible equality."""
    if n < 0:
        return -1
    d = n*n-a-b
    if d < 0:
        return -1
    diff = d*d-4*a*b
    return (diff > 0)-(diff < 0)


def accepts(n, root, start, count):
    # The no-wrap bound identifies the nearest turn as root.
    x = start+location(n, start, count)*start//count
    a, b, c = 32*(x*x+n*n), 64*x*root*root, 8*(x+n)
    return compare(c-1, a, b) <= 0 <= compare(c+1, a, b)


def endpoint(start, count):
    """Round 8 sqrt(X) (Phi - sqrt(n)) using exact half-unit comparisons."""
    n = start+start//count-1
    scale = 2*10**9
    a = 32*(start*start+n*n)*scale**2
    b = 64*start*n*scale**2
    c = 8*(start+n)*scale
    lo, hi = 0, c
    while hi-lo > 1:
        mid = (lo+hi)//2
        if compare(c-2*mid+1, a, b) >= 0:
            lo = mid
        else:
            hi = mid
    return lo


def measure(j, splits, scales):
    k = 1 << j
    start = k*k
    b = offset = 1
    while (offset*(b+1))**2 <= k:
        b += 1
        offset *= b
    assert offset**2 <= k < (offset*(b+1))**2 and offset < 2*k+1
    last = isqrt(2*start-1-offset)
    assert last*last+offset < 2*start <= (last+1)**2+offset
    roots = range(k, last+1)
    h = len(roots)
    for name, count in (("three", 3), ("log", 2*j), ("eighth", 1 << (j//4)),
                        ("quarter", 1 << (j//2)), ("support", 2*h)):
        scores = split(start, count, roots, offset)
        splits.append((j, start, offset, h, name, count, *scores))
        if name in ("three", "support"):
            continue
        assert count**8 >= start and Q(1, 64)+Q(offset, 2*k) < Q(1, 2)
        hits = sum(accepts(m*m, m, start, count) for m in roots)
        extra = sum(accepts(m*m+offset, m, start, count) for m in roots)
        score = Q(hits+h-extra, 2*h)
        scales.append((j, name, count, h, hits, extra, score, endpoint(start, count)))


def save(name, header, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def run():
    splits, scales = [], []
    for j in (8, 12, 16, 20):
        measure(j, splits, scales)
    save("split.csv", "j N M H schedule B split equal chosen", splits, 20)
    save("scales.csv", "j schedule B H accepted false_yes accuracy drift", scales, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
