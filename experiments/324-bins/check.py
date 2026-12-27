"""324. Independent checks by rotating masks and inspecting breakpoint angles."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

NAMES = ("consecutive", "odd", "extra")


def rows(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        yield from reader


def compare(table, expected, details=False):
    actual = next(table, None)
    assert actual is not None and len(actual) == len(expected)
    for field, value in zip(actual, expected):
        observed = field if isinstance(value, str) else Q(field)
        assert observed == value, ("Unresolved table disagreement", expected, actual)
    if details:
        print(*actual)


def masks(b, digits):
    width = 1 << (2*b)
    pattern = sum(1 << x for x in digits)
    mask = (1 << width)-1
    return [((pattern << j) & mask) | (pattern >> (width-j)) for j in range(width)]


def packing_lists(size):
    odd = list(range(1, 2*size, 2))
    return (list(range(1, size+1)), odd, [2]+odd[:-1])


def lattice_size(labels, a, bins):
    covered = 0
    for i, n in enumerate(labels):
        active = bins[(a*n) % len(bins)]
        if covered & active:
            return i
        covered |= active
    return len(labels)


def lattice(b, bins, table, previous, details):
    size = 2**b
    period = len(bins)
    lists = packing_lists(size)
    sizes = []
    for a in range(period):
        full, odd, added = (lattice_size(label, a, bins) for label in lists)
        extra = added-1
        assert 1 <= full <= size and 1 <= odd <= size
        assert 0 <= extra <= min(size-1, odd)
        if b >= 2:
            assert full < size and odd < size
            if a % 2:
                assert odd == 2*previous[a % len(previous)][0]
            else:
                assert odd == previous[(a//2) % len(previous)][0]
            if a % 4 == 2:
                assert extra == odd
        compare(table, (b, a, full, odd, extra))
        sizes.append((full, odd, extra))
    if details:
        print("Grid depth", b, "maximal sizes", *map(max, zip(*sizes)))
    return sizes


def gap_means(b, gaps):
    total = count = Q(0)
    for d in gaps:
        j = 0
        while d % 4 == 0:
            j += 1
            d //= 4
        if d % 2:
            total += Q(2**j, 2**b)
            count += Q(3, 4)**(b-j-1)
    return total, count


def tradeoffs(b, digits, bins, table, details, misses):
    period = len(bins)
    m = len(digits)
    pairs = Counter((v-u) % period for u in digits for v in digits)
    for n in (m//4, m//2, m):
        for name in NAMES:
            if name == "consecutive":
                labels = list(range(1, n+1))
                gaps = list(range(1, n))
            else:
                labels = list(range(1, 2*n, 2))
                gaps = list(range(2, 2*n, 2))
                if name == "extra":
                    labels.insert(1, 2)
                    gaps += list(range(1, max(2, 2*n-2), 2))
            avg, conflict_avg = gap_means(b, gaps)
            if name == "extra":
                assert avg == odd_avg+Q(max(1, n-1), m)
            else:
                assert avg <= Q(n-1, m)
                if name == "odd":
                    odd_avg = avg
            costs = []
            total_conflicts = 0
            for step in range(1, period, 2):
                values = [pairs[step*d % period] for d in gaps]
                costs.append((sum(values), step))
                total_conflicts += len(values)-values.count(0)
            assert sum(v for v, a in costs) == avg*m*len(costs)
            assert total_conflicts == conflict_avg*len(costs)
            best, a = min(costs)
            covered = 0
            awards = []
            for x in labels:
                bits = bins[x*a % period]
                awards.append((bits & ~covered).bit_count())
                covered |= bits
            worst = Q(min(awards), m)
            mean = Q(covered.bit_count(), m*len(labels))
            upper = min(1, Q(m, len(labels)))
            bound = Q(best, m)
            assert 1-worst <= bound <= avg
            assert 0 <= worst <= mean <= upper <= 1
            compare(table, (b, n, name, a, avg, conflict_avg, bound, worst, mean, upper), details)
            if b == 6 and name != "extra":
                if n == m//4 and worst < Q(95, 100):
                    misses.append((name, n, "worst below .95"))
                if n == m and mean < Q(7, 10):
                    misses.append((name, n, "mean below .70"))
                if n == m and worst < Q(1, 2):
                    misses.append((name, n, "worst below .50"))


def all_positions(labels, bins, extra):
    # At a breakpoint the probability-one support can omit a zero-mass
    # endpoint. Every right-hand interval can only add support.
    scale = 3*lcm(*labels)
    cuts = set()
    for n in labels:
        unit = scale//(3*n)
        for j in range(n):
            cuts.update((3*j*unit, (3*j+2)*unit))
    cuts = sorted(cuts)
    period = len(bins)
    best = [(-1, 0), (-1, 0)]
    for a in range(period):
        for v in cuts:
            angle = a*scale+v
            covered = every = 0
            size = strict = 0
            for x in labels:
                slot, tail = divmod(x*angle, scale)
                bits = bins[slot % period]
                if 3*tail > 2*scale:
                    bits |= bins[(slot+1) % period]
                if covered & bits:
                    break
                if strict == size:
                    wider = bits
                    if 3*tail == 2*scale:
                        wider |= bins[(slot+1) % period]
                    if not every & wider:
                        every |= wider
                        strict += 1
                covered |= bits
                size += 1
            for i, length in enumerate((size, strict)):
                if length-extra > best[i][0]:
                    best[i] = length-extra, Q(angle, scale*period)
    return best


def packing(b, sizes, bins, table, details, exceptions, improvements):
    m = 2**b
    for name, labels, values in zip(NAMES, packing_lists(m), zip(*sizes)):
        grid = max(values)
        where = Q(values.index(grid), len(bins))
        usual, strict = all_positions(labels, bins, int(name == "extra"))
        compare(table, (b, name, grid, where, *usual, *strict), details)
        assert grid <= strict[0] <= usual[0] <= m-int(name == "extra")
        if name != "extra" and b >= 2:
            assert usual[0] < m
        if usual[0] > grid:
            improvements.append((b, name))
        if strict[0] < usual[0]:
            exceptions.append((b, name, "every sequence fits fewer counts"))


def check(details):
    grid = rows("positions.csv", "b a consecutive odd extra")
    scores = rows("tradeoffs.csv", "b N list a mean_F mean_conflicts F worst mean upper")
    limits = rows("packing.csv", "b list grid_N grid_x probability_N probability_x every_N every_x")
    previous = []
    misses, improvements, extra_costs = [], [], []
    for b in range(1, 7):
        digits = [int(format(j, "b"), 4) for j in range(1 << b)]
        bins = masks(b, digits)
        sizes = lattice(b, bins, grid, previous, details)
        if b >= 2:
            tradeoffs(b, digits, bins, scores, details, misses)
        if b <= 4:
            packing(b, sizes, bins, limits, details, misses, improvements)
            if b >= 2 and max(t[1] for t in sizes) > max(t[2] for t in sizes):
                extra_costs.append(b)
        previous = sizes
    assert all(next(source, None) is None for source in (grid, scores, limits))
    if not improvements:
        misses.append("No unrestricted position improved on the grid")
    if not extra_costs:
        misses.append("Allowing 2 never reduced the best odd grid capacity at depths 2 to 4")
    print("324 checked 5460 positions, 45 score comparisons and 12 packing rows.")
    print("Probability-one improvements over grid", improvements, "extra count costs", extra_costs)
    print("Failed guesses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
