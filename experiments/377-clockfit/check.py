"""377. Recount perfect unions in two halves and bound edge distances independently."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**15


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    labels = {}
    for n in range(start, 2*start):
        if all(n % j for j in range(2, z+1)):
            labels[n] = int(any(n % d == 0 for d in range(z+1, isqrt(n)+1)))
    c = sum(labels.values())
    p = len(labels)-c
    assert min(p, c) > 0
    return (start, z, p, c), labels


def enclose(n, r, bits):
    lo, hi = r << bits, (r+n) << bits
    target = (r*r+n*n) << (2*bits)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid*mid <= target:
            lo = mid
        else:
            hi = mid
    return lo, lo if lo*lo == target else hi, bits


def index(n, r, w, a, b, bracket):
    if not w and not b:
        return a*n//3
    slope = 2*r*(33*w+b)
    left, right, bits = bracket
    while True:
        base = (a*n+slope*r) << bits
        low = (base-slope*right)//(3 << bits)
        high = (base-slope*left)//(3 << bits)
        if low == high:
            return low
        left, right, bits = enclose(n, r, bits*2)


def subsets(groups):
    result = [[] for _ in range(8)]
    for length in range(len(groups)+1):
        for subset in combinations(groups, length):
            mask = sum(subset)
            size = mask.bit_count()
            if size <= 7:
                result[size].append(mask)
    return result


def menu(labels, r, w, roots):
    costs = []
    fits = Counter()
    perfect = []
    for b in range(33):
        for a in range(33):
            marks = {}
            population = [[0, 0] for _ in range(11)]
            for j, (n, label) in enumerate(labels.items()):
                k = index(n, r, w, a, b, roots[n]) % 11
                population[k][label] += 1
                marks[k] = marks.get(k, 0)+(1 << j)
            loss = sum(min(7*u, 23*v) for u, v in population)
            costs.append(loss)
            if not loss:
                mask = sum(1 << i for i, (_, v) in enumerate(population) if v)
                perfect.append((r, w, a, b, mask, len(marks)))
            groups = list(marks.values())
            cut = len(groups)//2
            first = subsets(groups[:cut])
            second = subsets(groups[cut:])
            for left, right in zip(first, reversed(second)):
                for x in left:
                    for y in right:
                        fits[x+y] += 1
    return fits, costs, perfect


def summarize(r, w, costs, fits):
    loss = min(costs)
    freq = Counter(fits.values())
    realizable = sum(freq.values())
    return (r, w, len(costs), 1-F(loss, 322), costs.count(loss), 2035800,
            realizable, F(realizable, 2035800), freq[1], max(freq, default=0),
            sum(i*freq[i] for i in freq))


def selection(labels):
    totals = Counter()
    cases, perfect, costs = [], [], []
    target = sum(1 << j for j, value in enumerate(labels.values()) if value)
    for r in (1, 128, 268435456):
        roots = {n: enclose(n, r, 128) for n in labels}
        for w in (0, 128, 16384):
            mult, loss, exact = menu(labels, r, w, roots)
            assert mult[target] == len(exact)
            cases.append(summarize(r, w, loss, mult))
            totals.update(mult)
            costs.extend(loss)
            perfect.extend(exact)
    cases.append(summarize(-1, -1, costs, totals))
    winner, = perfect
    assert winner[:2] == (128, 128)
    return cases, winner[2:]


def same(left, right):
    # Equality test if two intervals still touch. Check signs before
    # squaring a + b sqrt(d) = c sqrt(f), then the squared identity.
    a, b, d = left
    other, c, f = right
    a -= other

    def sign(x):
        return (x > 0)-(x < 0)

    if a*b < 0:
        direction = sign(a)*sign(a*a-b*b*d)
    else:
        direction = sign(a+b)
    gap = c*c*f-a*a-b*b*d
    return (direction == sign(c) and sign(gap) == sign(a*b)
            and gap**2 == 4*a*a*b*b*d)


def candidates(labels, winner, bits):
    a, b, mask, _ = winner
    x, t = F(a, 33), 128+F(b, 33)
    groups = [[], [], []]
    for n, label in labels.items():
        r = 128
        bracket = enclose(n, r, bits)
        j = index(n, r, 128, a, b, bracket)
        assert (mask >> (j % 11)) & 1 == label
        d = r*r+n*n
        slow, fast = (2*r*(F(root, 1 << bits)-r) for root in bracket[:2])
        for side in (0, 1):
            s = (-1)**side
            gap = n*x-F(j+side, 11)
            low, high = sorted([s*(gap-t*rate) for rate in (slow, fast)])
            low = max(0, low)
            assert high >= low and slow > 0
            c, e = s*(gap+2*r*r*t), -s*2*r*t
            h = s*gap/(2*r*n*n)
            for i, (lo, hi, expr) in enumerate((
                    (low, high, (c, e, d)), (low/n, high/n, (c/n, e/n, d)),
                    (low/fast, high/slow, (h*r-s*t, h, d)))):
                groups[i].append((n, j % 11, side, lo, hi, expr))
    return groups


def resolve(group):
    upper = min(item[4] for item in group)
    possible = [item for item in group if item[3] <= upper]
    n, k, side, lo, hi, expr = possible[0]
    if not all(same(expr, item[-1]) for item in possible[1:]):
        return None
    lo *= UNIT
    hi *= UNIT
    if floor(lo) == floor(hi) and ceil(lo) == ceil(hi):
        return n, k, side, floor(lo), ceil(hi)
    integer = ceil(lo)
    if same(expr, (F(integer, UNIT), 0, 1)):
        return n, k, side, integer, integer
    return None


def margins(labels, winner):
    bits = 128
    while True:
        results = [resolve(group) for group in candidates(labels, winner, bits)]
        if all(results):
            return [(i, *winner, *row) for i, row in enumerate(results)]
        bits *= 2


def evaluate(counts, labels, winner, i):
    start, _, p, c = counts
    a, b, mask, _ = winner
    errors = [0, 0]
    first = None
    for n, label in labels.items():
        if i < 4:
            r = start if i & 2 else 128
            w = start if i & 1 else 128
            k = index(n, r, w, a, b, enclose(n, r, 128)) % 11
            decision = (mask >> k) & 1
        else:
            k = floor(F(11*927*n, 4378)+F(76, 199)) % 11
            decision = int(k in (2, 3, 4, 6, 9))
        if decision != label:
            errors[label] += 1
            if first is None:
                first = n, k, 1-label
    score = 1-F(c*errors[0]+p*errors[1], 2*p*c)
    return (*counts, i, int(i == 4 and start <= 256), p-errors[0], c-errors[1],
            score, *(first or (-1, -1, -1)))


def below(labels, winner, i, threshold):
    bits = 128
    while True:
        group = candidates(labels, winner, bits)[i]
        if min(item[4] for item in group) < threshold:
            return True
        if all(item[3] >= threshold or same(item[-1], (threshold, 0, 1)) for item in group):
            return False
        bits *= 2


def check(details):
    hits = 0
    misses = []
    unresolved = []

    def test(case, name, passed, forecast=False):
        nonlocal hits
        if passed:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    def table(name, columns, size, rows):
        with (HERE/name).open(newline="") as stream:
            actual = list(csv.reader(stream))
        assert len(rows) == size
        assert actual and actual[0] == columns.split() and len(actual) == size+1
        for i, row in enumerate(rows):
            test((name, i), "all fields", actual[i+1] == list(map(str, row)))
            if details:
                print(name, *row)

    counts, labels = classroom(128)
    assert counts == (128, 8, 23, 7)
    menus, winner = selection(labels)
    edges = margins(labels, winner)
    test(128, "compromise training", evaluate(counts, labels, winner, 4)[8] == F(19, 23))
    known = [(F(22, 23), 66), (F(43, 46), 3), (F(22, 23), 6),
             (F(22, 23), 2), (1, 1), (F(22, 23), 3)] + [(F(22, 23), 6)]*3+[(1, 1)]
    for i, row in enumerate(menus):
        r, w, size, best, winners, total, fitted, frac, once, top, uses = row
        test((r, w), "371 results", (best, winners) == known[i])
        test((r, w), "multiplicity ranges", size == (9801 if i == 9 else 1089)
             and 0 <= once <= fitted <= total and 0 <= frac <= 1
             and 0 <= top <= size and 2*fitted-once <= uses <= fitted*top)
    test(128, "multiplicity total", sum(row[-1] for row in menus[:-1]) == menus[-1][-1])
    test(128, "large radius", menus[6][6:] == menus[7][6:] == menus[8][6:])
    test(128, "single fraction", menus[4][7] < F(1, 20), True)
    test(128, "full beats single", menus[9][7] > menus[4][7], True)
    test(128, "full below 368", menus[9][7] < F(206518, 2035800), True)
    for i in (4, 9):
        test(i, "majority unique", 2*menus[i][8] > menus[i][6], True)
    test(128, "all bins occupied", winner[3] == 11, True)
    for i, denom in enumerate((100, 125686, 10000000)):
        lo, hi = edges[i][-2:]
        test(i, "radius bounds", 0 <= lo <= hi <= UNIT and hi-lo <= 1)
        test(i, "small radius", below(labels, winner, i, F(1, denom)), True)

    later = []
    ceiling = {256: F(1073, 1290), 1024: F(8789, 13289), 8192: F(101923, 180940)}
    for start in (256, 512, 1024, 2048, 4096, 8192, 16384):
        counts, labels = classroom(start)
        rows = [evaluate(counts, labels, winner, i) for i in range(5)]
        later.extend(rows)
        scores = [row[8] for row in rows]
        test(start, "transfer ranges", all(0 <= row[6] <= row[2] and 0 <= row[7] <= row[3]
             and 0 <= row[8] <= 1 for row in rows))
        if start in ceiling:
            test(start, "371 optimum", scores[3] <= ceiling[start])
        for i in range(4):
            test((start, i), "middle third", F(1, 3) < scores[i] < F(2, 3), True)
        test(start, "scaled beats fixed", scores[3] > scores[0], True)
        if start == 256:
            test(start, "compromise training", scores[4] == F(1069, 1290))
        else:
            test(start, "launch below two thirds", scores[4] < F(2, 3), True)
            test(start, "launch beats fixed", scores[4] > scores[0], True)

    table("selection.csv", "R w settings best winners labelings fittable fraction once "
          "maximum occurrences", 10, menus)
    table("margins.csv", "error a b mask occupied n bin edge lower upper", 3, edges)
    table("transfer.csv", "N z primes composites rule training right_prime right_composite "
          "score wrong bin prime", 35, later)
    print("377 checked 10 selection rows, 3 margins and 35 transfer scores.")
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
