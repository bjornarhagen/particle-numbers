"""380. Check intervals of prime noise and solve for all active weight constraints."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
NOISE = [F(1, i) for i in (3, 4, 5, 6, 8)]


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    grids = []
    candidate = z
    while len(grids) < 8:
        candidate += 1
        if all(candidate % d for d in range(2, isqrt(candidate)+1)):
            grids.append(candidate)
    assert grids[-1] < start
    by_mark = [Counter(), Counter()]
    hist = Counter()
    for n in range(start, 2*start):
        if any(n % d == 0 for d in range(2, z+1)):
            continue
        label = int(any(n % d == 0 for d in range(z+1, isqrt(n)+1)))
        by_mark[label][n % grids[0]] += 1
        if label:
            hits = frozenset(i for i, q in enumerate(grids) if n % q == 0)
            hist[hits] += 1
    p, c = (sum(group.values()) for group in by_mark)
    assert min(p, c) > 0 and sum(hist.values()) == c
    errors = sum(min(c*by_mark[0][i], p*by_mark[1][i]) for i in range(grids[0]))
    return (start, z, p, c), grids, hist, 1-F(errors, 2*p*c)


def cost(grids, weights):
    sites = set()
    for q, weight in zip(grids, weights):
        if weight:
            sites.update(F(i, q) for i in range(q))
    return len(sites)


def overlap(signal, eta):
    common = max(0, min(eta, signal+eta)-max(-eta, signal-eta))
    return common/(2*eta)


def score(hist, eta, *readings):
    losses = 0
    for pattern, count in hist.items():
        missed = 1
        for weights in readings:
            signal = sum(weights[i] for i in pattern)
            missed *= overlap(signal, eta)
        losses += count*missed
    return 1-losses/(2*sum(hist.values()))


def equal(indices, length):
    return tuple(F(int(i in indices), len(indices)) for i in range(length))


def best_subset(hist, eta, length, sizes):
    top = F(0)
    mask, chosen = None, None
    for size in sizes:
        for indices in combinations(range(length), size):
            reading = equal(indices, length)
            value = score(hist, eta, reading)
            bits = sum(2**i for i in indices)
            if value > top or (value == top and bits < mask):
                top, mask, chosen = value, bits, reading
    return mask, top, chosen


def batches(counts, grids, hist, plain):
    eta = F(1, 8)
    mask, best, chosen = best_subset(hist, eta, 8, [4])
    first = equal(range(4), 8)
    second = equal(range(4, 8), 8)
    all_grids = equal(range(8), 8)
    totals = [0]*3
    for pattern, count in hist.items():
        totals[min(2, len(pattern))] += count
    assert sum(totals) == counts[-1]
    once = cost(grids, all_grids)
    return (*counts, *grids, *totals, plain, mask,
            score(hist, eta, first), cost(grids, first),
            best, cost(grids, chosen), score(hist, eta, all_grids), once,
            score(hist, eta, all_grids, all_grids), 2*once,
            score(hist, eta, first, second), cost(grids, first)+cost(grids, second))


def eliminate(rows):
    # Eliminate on both right sides, keeping each equation integral.
    for j in range(5):
        pivot = next((i for i in range(j, 5) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        target = rows[j]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [target[j]*a-row[j]*b for a, b in zip(row, target)]
    return tuple((row[5], row[6], row[i]) for i, row in enumerate(rows))


def vertices():
    total = [1, 1, 1, 1, 1, 1, 0]
    conditions = []
    for size in range(1, 5):
        for subset in combinations(range(5), size):
            row = [int(i in subset) for i in range(5)]
            conditions.append(row+[0, 1])
            if size == 1:
                conditions.append(row+[0, 0])
    affine = set()
    for active in combinations(conditions, 4):
        solved = eliminate([total, *active])
        if solved:
            affine.add(solved)
    points = {eta: set() for eta in NOISE}
    for solved in affine:
        for eta in NOISE:
            k = eta.denominator
            vector = tuple(F(k*u+2*v, k*d) for u, v, d in solved)
            if min(vector) >= 0:
                assert sum(vector) == 1
                points[eta].add(vector)
    return {eta: sorted(values) for eta, values in points.items()}


def weights(start, grids, hist, eta, points):
    mask, best, uniform = best_subset(hist, eta, 5, range(1, 6))
    value = 0
    for point in points:
        result = score(hist, eta, point)
        if result > value:
            chosen, value = point, result
    return (start, eta, mask, best, cost(grids, uniform),
            *chosen, value, cost(grids, chosen))


def load(name, columns, size):
    with (HERE/name).open(newline="") as stream:
        contents = list(csv.reader(stream))
    assert len(contents) == size+1 and contents[0] == columns.split()
    return iter(contents[1:])


def check(details):
    hits = 0
    unresolved, misses = [], []

    def test(case, name, passed, forecast=False):
        nonlocal hits
        if passed:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    def compare(case, table, row):
        test(case, "all fields", next(table) == list(map(str, row)))
        if details:
            print(*row)

    batch_rows = load("batches.csv", "N z primes composites q0 q1 q2 q3 q4 q5 q6 q7 "
                      "none one multiple plain mask first first_cost best best_cost "
                      "together together_cost repeat repeat_cost split split_cost", 5)
    weight_rows = load("weights.csv", "N eta mask equal equal_cost w0 w1 w2 w3 w4 "
                       "optimum cost", 25)
    points = vertices()
    improved = unequal = integral = False
    for start in (128, 256, 1024, 8192, 65536):
        counts, grids, hist, plain = classroom(start)
        row = batches(counts, grids, hist, plain)
        compare(start, batch_rows, row)
        first, best, together, repeated, split = row[17::2]
        one = score(hist, F(1, 8), equal([0], 8))
        test(start, "batch scores", all(F(1, 2) <= x <= 1 for x in (*row[17::2], plain)))
        test(start, "batch positions", all(1 <= x <= 2*sum(grids) for x in row[18::2]))
        test(start, "first grid", plain >= one)
        test(start, "four grids", best >= first)
        test(start, "repeated", repeated >= together)
        test(start, "all eight detected", split >= max(first, best, together, repeated))
        improved |= best > first
        test(start, "first four beat plain", first > plain, True)
        test(start, "repeat beats one", repeated > together, True)
        test(start, "split beats repeat", split > repeated, True)
        small = Counter()
        for pattern, count in hist.items():
            small[frozenset(i for i in pattern if i < 5)] += count
        cap = 1-F(small[frozenset()], 2*counts[3])
        for eta in NOISE:
            case = (start, eta)
            result = weights(start, grids, small, eta, points[eta])
            compare(case, weight_rows, result)
            chosen = result[5:10]
            uniform, unrestricted = result[3], result[10]
            test(case, "convex weights", min(chosen) >= 0 and sum(chosen) == 1)
            test(case, "costs", all(0 < result[j] <= sum(grids[:5]) for j in (4, 11)))
            test(case, "scores", F(1, 2) <= uniform <= unrestricted <= cap <= 1)
            unequal |= unrestricted > uniform
            if (1/(2*eta)).denominator == 1:
                integral |= unrestricted > uniform

    test("all", "some best four beat first", improved, True)
    test("all", "unequal optimum improves", unequal, True)
    test("all", "equal sufficient for integral reciprocal width", not integral, True)
    print("380 checked 5 batch comparisons and 25 weight optimizations.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
