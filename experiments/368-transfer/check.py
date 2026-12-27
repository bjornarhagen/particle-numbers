"""368. Check labels by anchored cuts and transfer by intersecting line segments."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    labels = {}
    for n in range(start, 2*start):
        if any(n % d == 0 for d in range(2, z+1)):
            continue
        labels[n] = int(all(n % d for d in range(z+1, isqrt(n)+1)))
    p = sum(labels.values())
    return (start, z, p, len(labels)-p), labels


def partial(groups):
    unions = [0]
    for group in groups:
        unions += [mask+group for mask in unions]
    by_size = [[] for _ in range(8)]
    for mask in unions:
        size = mask.bit_count()
        if size <= 7:
            by_size[size].append(mask)
    return by_size


def anchored(labels):
    items = list(labels)
    target = sum(1 << i for i, n in enumerate(items) if labels[n] == 0)
    results = set()
    for anchor in items:
        gaps = [n-anchor for n in items]
        denominators = {abs(g) for g in gaps if g}
        cuts = sorted({F(k, d) for d in denominators for k in range(d+1)})
        seen = set()
        for lo, hi in zip(cuts, cuts[1:]):
            mid = (lo+hi)/2
            whole = [g*mid.numerator//mid.denominator for g in gaps]
            for j in range(11):
                bins = [0]*11
                for i, (g, b) in enumerate(zip(gaps, whole)):
                    bins[(g*j+b) % 11] += 1 << i
                entries = frozenset(filter(None, bins))
                if entries in seen:
                    continue
                seen.add(entries)
                groups = list(entries)
                cut = len(groups)//2
                left, right = partial(groups[:cut]), partial(groups[cut:])
                for u, v in zip(left, reversed(right)):
                    if u and v:
                        results.update(x+y for x in u for y in v)
    assert target in results
    return len(results)


def ordinate(line, y):
    intercept, offset = line
    return intercept-offset*y


def polygon(left, right, low, high):
    corners = [(x, ordinate(line, x))
               for x, line in ((left, low), (right, low), (right, high), (left, high))]
    area = sum(x*y2-x2*y for (x, y), (x2, y2) in zip(corners, corners[1:]+corners[:1]))
    assert area > 0
    return area/22


def training_cells(labels):
    cuts = sorted(F(r, s) for s in range(1, 128) for r in range(s+1) if gcd(r, s) == 1)
    cells = []
    tested = winners = count = 0
    for left, right in zip(cuts, cuts[1:]):
        r, s = left.numerator, left.denominator
        # Immediately right of the vertex the fastest edge moves
        # first in a tie. Exact integer phases wrap just below t=1.
        changes = []
        for n in labels:
            d = n-128
            changes.append(((-d*r) % s or s, -d, n, d*r//s))
        changes.sort()
        changes.append((s+1, 0, None, 0))
        for j in range(11):
            tested += 1
            here = False
            floors = {}
            bins = [[0, 0] for _ in range(11)]
            for _, minus_d, n, b in changes[:-1]:
                floors[n] = b-minus_d*j
                bins[floors[n] % 11][labels[n]] += 1
            low = (0, 0)
            for _, minus_d, n, b in changes:
                high = (b+1, -minus_d)
                count += 1
                if not any(u and v for u, v in bins):
                    table = tuple(int(u == 0) for u, v in bins)
                    cells.append((left, right, low, high, j, floors.copy(), table))
                    here = True
                if n is not None:
                    bins[floors[n] % 11][labels[n]] -= 1
                    floors[n] += 1
                    bins[floors[n] % 11][labels[n]] += 1
                low = high
            winners += here
    return tested, winners, count, cells


def contacts(cells):
    best = None
    for floors in {tuple(sorted(cell[5].items())) for cell in cells}:
        for (n, a), (m, b) in combinations(floors, 2):
            # Solve for 11(x-r) or 11(x+r) and the common shift.
            end = F(b-a, m-n)
            for side in (0, 1):
                h = a+side-n*end
                if side and any(v*end+h > k+1 for v, k in floors):
                    continue
                if not side and any(v*end+h < k for v, k in floors):
                    continue
                # The opposite contact may reuse either of the two counts.
                for v, k in floors:
                    other = (k+1-side-h)/v
                    lower, upper = (other, end) if side else (end, other)
                    if lower >= upper:
                        continue
                    if any(i*lower+h < q or i*upper+h > q+1 for i, q in floors):
                        continue
                    key = ((lower-upper)/22, (lower+upper)/22 % 1, h % 1)
                    if best is None or key < best:
                        best = key
    minus_r, x, shift = best
    return -minus_r, x, shift


def bin_at(n, x, shift):
    phase = 11*n*x+shift
    return phase.numerator//phase.denominator % 11


def camera(labels, x, shift):
    bins = [[0, 0] for _ in range(11)]
    for n, truth in labels.items():
        bins[bin_at(n, x, shift)][truth] += 1
    calls = tuple(int(F(p, 23) >= F(c, 7)) for c, p in bins)
    return x, shift, calls


def test(model, labels):
    x, shift, calls = model
    wrong = [0, 0]
    totals = [0, 0]
    first = (-1, -1, -1)
    for n, truth in labels.items():
        index = bin_at(n, x, shift)
        totals[truth] += 1
        if calls[index] != truth:
            wrong[truth] += 1
            if first[0] < 0:
                first = n, index, truth
    return 1-sum(F(a, b) for a, b in zip(wrong, totals))/2, first


def subdivisions(left, right, low, high, labels):
    segments = []
    cuts = {left, right}
    for n in labels:
        d = n-128
        assert d > max(low[1], high[1])
        for k in range(int(d*left), int(d*right)+2):
            # This steeper line enters through the top, leaves
            # through the bottom, or is clipped at the vertical ends.
            lo = max(left, F(k-high[0], d-high[1]))
            hi = min(right, F(k-low[0], d-low[1]))
            if lo >= hi:
                continue
            cuts.update((lo, hi))
            for a, b, u, v in segments:
                if u != d and lo < b and a < hi:
                    y = F(k-v, d-u)
                    if lo < y < hi and a < y < b:
                        cuts.add(y)
            segments.append((lo, hi, d, k))
    parts = sorted(cuts)
    for a, b in zip(parts, parts[1:]):
        y = (a+b)/2
        active = [(k, d) for lo, hi, d, k in segments if lo < y < hi]
        active.sort(key=lambda line: ordinate(line, y))
        yield a, b, y, active


def transfer(cells, labels, p, c):
    losses = defaultdict(F)
    for left, right, low, high, j, _, table in cells:
        for a, b, y, active in subdivisions(left, right, low, high, labels):
            # Start at the top of the cell and work down. No new
            # count lies on that edge at an interior sample y.
            u, v = y.numerator, y.denominator
            edge = high[0]*v-high[1]*u
            lost = 0
            for n, truth in labels.items():
                d = n-128
                k, rem = divmod(d*u+edge, v)
                assert rem
                if table[(d*j+k) % 11] != truth:
                    lost += c if truth else p
            previous = high
            for k, d in reversed(active):
                line = k, d
                losses[lost] += polygon(a, b, line, previous)
                truth = labels[d+128]
                after = (d*j+k) % 11
                lost += (c if truth else p)*(
                    int(table[after-1] != truth)-int(table[after] != truth))
                previous = line
            losses[lost] += polygon(a, b, low, previous)
    return {1-F(wrong, 2*p*c): area for wrong, area in losses.items()}


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, case, name, agrees, passed):
        if not agrees:
            self.open.append((case, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((case, name))


def load(name, header, count):
    with (BASE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def check(details):
    fit = load("fit.csv", "N z primes composites labelings realizable fraction pieces "
               "winning_pieces cells perfect_cells area radius x rotation aligned", 1)
    future = load("transfer.csv", "N z primes composites aligned representative scores minimum "
                  "mean maximum better tied first_error bin is_prime", 3)
    tests = Tests()
    counts, labels = classroom(128)
    labelings = 1
    for i in range(1, 8):
        labelings = labelings*(len(labels)+1-i)//i
    possible = anchored(labels)
    fraction = F(possible, labelings)
    tested, winners, count, cells = training_cells(labels)
    total = sum(polygon(*cell[:4]) for cell in cells)
    radius, x, shift = contacts(cells)
    aligned = camera(labels, F(1, 11), F(0))
    representative = camera(labels, x, shift)
    fixed, _ = test(aligned, labels)
    perfect, _ = test(representative, labels)
    direct = min(min(a % 1, -a % 1)/(11*n)
                 for n in labels for a in (11*n*x+shift,))
    row = (*counts, labelings, possible, fraction, tested, winners, count,
           len(cells), total, radius, x, shift, fixed)
    fits = next(fit) == list(map(str, row))
    tests.record(128, "fields", fits, True)
    tests.record(128, "populations", fits, counts == (128, 8, 23, 7) and labelings == 2035800)
    tests.record(128, "training pieces", fits, (tested, winners) == (54538, 38) and count == 31*tested)
    tests.record(128, "counts and area", fits, winners <= len(cells) <= 31*winners
                 and 0 < fraction <= 1 and 0 < total <= 1)
    tests.record(128, "training scores", fits, perfect == 1 and fixed == F(21, 23))
    tests.record(128, "radius", fits, 0 < radius == direct <= F(1, 22*max(labels)))
    tests.record(128, "labeling forecast", fits, fraction < F(1, 4))
    tests.record(128, "area forecast", fits, total < F(1, 1000))
    tests.record(128, "tolerance forecast", fits, radius > F(1, 100000))
    if details:
        print("Training", *row)
        for i in range(11):
            hits = [n for n in labels if bin_at(n, x, shift) == i]
            print("Bin", i, "calls prime", representative[2][i], "training counts", hits)

    for start in (256, 512, 1024):
        counts, labels = classroom(start)
        _, _, p, c = counts
        fixed, _ = test(aligned, labels)
        selected, error = test(representative, labels)
        law = transfer(cells, labels, p, c)
        area = sum(law.values())
        mean = sum(score*w for score, w in law.items())/area
        below = sum(w for score, w in law.items() if score < fixed)/area
        tied = law.get(fixed, F(0))/area
        above = 1-below-tied
        row = (*counts, fixed, selected, len(law), min(law), mean,
               max(law), above, tied, *error)
        agreed = next(future) == list(map(str, row))
        ok = fits and agreed
        tests.record(start, "fields", agreed, True)
        tests.record(start, "total area", ok, area == total and min(law.values()) > 0)
        tests.record(start, "scores", ok, 0 <= fixed <= 1 and 0 <= min(law) <= mean <= max(law) <= 1
                     and selected in law and 1 <= len(law) <= 2*p*c+1)
        better = sum(w for score, w in law.items() if score > fixed)/area
        tests.record(start, "comparison areas", ok, better == above and min(better, below, tied) >= 0)
        if start == 256:
            tests.record(start, "known grid maximum", ok, max(fixed, max(law)) <= F(77, 86))
        tests.record(start, "representative below 3/4", ok, selected < F(3, 4))
        tests.record(start, "mean below 3/4", ok, mean < F(3, 4))
        tests.record(start, "mean beats aligned", ok, mean > fixed)
        tests.record(start, "majority beats aligned", ok, above > F(1, 2))
        if details:
            print("Transfer", *row)
    assert next(fit, None) is None and next(future, None) is None
    assert tests.hits+len(tests.misses)+len(tests.open) == 34
    print("368 checked training fits, three-contact optimum and three transfer distributions.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
