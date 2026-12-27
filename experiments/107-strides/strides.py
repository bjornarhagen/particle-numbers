"""First unequal cubic readings in cyclic stride orbits."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
X, Y = (0, 1, 6, 10, 12, 19), (0, 6, 7, 12, 16, 25)
SCALES = (*range(1, 25), 27, 37, 54, 81, 137)


def triple_counts(positions, period, sign, counts):
    """Count each triple with a distinguished first, middle and last slot."""
    if len(positions) < 3:
        return
    for start in positions:
        offsets = [(p-start) % period for p in positions if p != start]
        for w in offsets:
            for j in offsets:
                if j < w:
                    counts[w, j] += sign


def differences(n, x, y, m, copies, deadline):
    # One traversal of the permutation i -> i+m on n slots.
    components = gcd(n, m)
    period = n // components
    counts = defaultdict(int)
    for first in range(components):
        i = first
        left, right = [], []
        for t in range(period):
            if i in x:
                left.append(t)
            if i in y:
                right.append(t)
            i = (i+m) % n
        triple_counts(left, period, copies, counts)
        triple_counts(right, period, -copies, counts)

    # At the first unequal step the two endpoint subtractions vanish.
    # For r=1/2, multiply by 2^(2w) before comparing.
    rows = defaultdict(list)
    for (w, j), contrast in counts.items():
        if contrast and w <= deadline:
            rows[w].append((j, 6*contrast))
    half = equal = 0
    polynomial = ()
    for w in sorted(rows):
        if not half and sum(c << j for j, c in rows[w]):
            half = w
            polynomial = tuple(sorted((2*w-j, c) for j, c in rows[w]))
        if not equal and sum(c for _, c in rows[w]):
            equal = w
        if half and equal:
            break
    return half, polynomial, equal


def measure(geometry, d, delays, controls):
    n = 27*d
    copies = d if geometry == "tiled" else 1
    if geometry == "mirror":
        x, y = {0, d, 3*d}, {0, 2*d, 3*d}
        cap = 18*d
    else:
        scale = d // copies
        x = {scale*i for i in X}
        y = {scale*i for i in Y}
        cap = 6*d
    counts = Counter()
    visible = delay_sum = cut = equal = 0
    for m in range(n):
        w, poly, flat = differences(n//copies, x, y, m, copies, cap)
        counts[w, poly] += 1
        visible += bool(w)
        delay_sum += w
        cut += 0 < w < cap
        equal += bool(flat)
    for (w, poly), size in sorted(counts.items()):
        text = " ".join(f"{e}={c}" for e, c in poly)
        delays.writerow([geometry, d, w, text, size])
    wait = delay_sum + (n-visible)*cap
    controls.writerow([geometry, d, n, cap, visible, delay_sum, wait, n, cut, equal])
    return {"C": visible, "D": delay_sum, "W": Fraction(wait, n)}


@lru_cache(None)
def zeta(k):
    # Bound each summand on an integer grid and the tail by integrals.
    scale, n = 10**30, 4096
    s = sum(scale // i**k for i in range(1, n+1))
    lo = Fraction(s, scale) + Fraction(1, (k-1)*(n+1)**(k-1))
    hi = Fraction(s+n, scale) + Fraction(1, (k-1)*n**(k-1))
    return lo, hi


def formulas(s):
    a, b, c, e = (zeta(i) for i in range(s-2, s+2))
    q = Fraction(1, 3**s)
    for side in (0, 1):
        yield {
            "C": 18*b[side] / (1-q),
            "D": 78*c[side]*a[side] / ((1-3*q)*b[1-side]),
            "W": b[side] * (2-6*q+Fraction(26, 9)*e[side]/c[1-side]) / (1-q),
        }


def decimal(q, upward=False):
    scale = 10**12
    ticks, rem = divmod(q.numerator*scale, q.denominator)
    if upward and rem:
        ticks += 1
    return f"{ticks//scale}.{ticks%scale:012d}"


def series(data):
    n = 24
    with (HERE/"series.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow("stat s through partial_floor formula_floor formula_ceil tail_ceil".split())
        for s in (4, 5, 6, 7):
            lo, hi = formulas(s)
            for name, bound, power in [("C", 27, 1), ("D", 162, 2), ("W", 6, 1)]:
                partial = sum(Fraction(data[d][name], d**s) for d in range(1, n+1))
                tail = Fraction(bound, (s-power-1)*n**(s-power-1))
                assert partial < lo[name] < hi[name] < partial + tail
                out.writerow([name, s, n, decimal(partial), decimal(lo[name]),
                              decimal(hi[name], True), decimal(tail, True)])


def main():
    with (HERE/"delays.csv").open("w", newline="") as f, \
         (HERE/"controls.csv").open("w", newline="") as g:
        delays, controls = (csv.writer(u, lineterminator="\n") for u in (f, g))
        delays.writerow("geometry d delay coefficients strides".split())
        controls.writerow(
            "geometry d strides deadline visible delay_sum wait_num wait_den cut equal".split())
        data = {}
        for geometry in ("stretched", "mirror", "tiled"):
            for d in SCALES if geometry == "stretched" else range(1, 13):
                row = measure(geometry, d, delays, controls)
                if geometry == "stretched":
                    data[d] = row
            print(geometry, "complete", flush=True)
    series(data)


if __name__ == "__main__":
    main()
