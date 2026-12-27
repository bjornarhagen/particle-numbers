"""385. Check photon histograms by convolution and search full count histories."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12
STEPS = 8192


def limits(tau, twice_gamma, cap, numerator):
    # Use 16*STEPS² for the common denominator of the three exponents.
    den = 16*STEPS**2
    ceiling = (2*tau+twice_gamma)*(den//4)
    site_limit = int(den*cap)
    lower = upper = 0
    for i in range(STEPS, 2*STEPS+1):
        loss = numerator*i*i
        h = min(ceiling-loss, tau*den-2*loss, site_limit)
        if 2*h <= den:
            a, b = 1, 2
        else:
            a, b = 4*h-den, 4*h
        if i == STEPS:
            start = h
        else:
            lower += a*UNIT//b
        if i < 2*STEPS:
            upper += -(-a*UNIT//b)
    return F(start, den), F(h, den), lower, upper


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    grids = []
    q = z
    while len(grids) < 8:
        q += 1
        if all(q % i for i in range(2, isqrt(q)+1)):
            grids.append(q)
    assert grids[-1] < start
    p, c = 0, 0
    patterns = Counter()
    for n in range(start, 2*start):
        if any(n % j == 0 for j in range(2, z+1)):
            continue
        if all(n % j for j in range(z+1, isqrt(n)+1)):
            p += 1
        else:
            c += 1
            patterns[frozenset(i for i, q in enumerate(grids) if n % q == 0)] += 1
    assert p > 0 and c > 0
    return (start, z, p, c), grids, patterns


def convolve(a, b):
    total = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            total[j+k] += x*y
    return total


def law(pattern, group, t, scale):
    p = F(1, 2)+F(len(pattern & group), 4*len(group))
    hits = int(p*scale)
    assert hits == p*scale
    terms = [1]
    for _ in range(t):
        terms = convolve(terms, [scale-hits, hits])
    return terms


def sites(grids, group):
    return len({F(j, grids[i]) for i in group for j in range(grids[i])})


def broad(start, grids, hist, photons, d):
    width, t = 8//d, photons//d
    groups = [set(range(i, i+width)) for i in range(0, 8, width)]
    c = start[3]
    full = set(range(8))

    def outcomes(pattern):
        repeated = law(pattern, full, t, 32)
        total = [1]
        for _ in range(d):
            total = convolve(total, repeated)
        assert total == law(pattern, full, photons, 32)
        batch_laws = (law(pattern, group, t, 32) for group in groups)
        return [prod(path) for path in product(*batch_laws)]

    prime = outcomes(frozenset())
    composite = [0]*len(prime)
    for pattern, count in hist.items():
        for j, mass in enumerate(outcomes(pattern)):
            composite[j] += count*mass
    assert sum(composite) == c*sum(prime) == c*32**photons
    loss = sum(min(u*c, v) for u, v in zip(prime, composite))
    first = sum(2**i for i in groups[0])
    score = 1-F(loss, 2*c*32**photons)
    return (*start, photons, d, 0, first, score, sum(sites(grids, g) for g in groups))


def optimized(counts, grids, hist, d):
    c, t = counts[3], 4//d
    patterns = Counter()
    for hits, number in hist.items():
        patterns[hits & frozenset(range(4))] += number
    labels = [frozenset(), *patterns]
    actions = {}
    likelihoods = {}
    for mask in range(1, 16):
        group = {j for j in range(4) if mask & 2**j}
        if d == 4 and len(group) > 1:
            continue
        actions[mask] = sites(grids, group)
        table = [law(pattern, group, t, 48) for pattern in labels]
        for i in range(t+1):
            likelihoods[mask, i] = [values[i] for values in table]

    @lru_cache(None)
    def masses(history):
        weights = [prod(likelihoods[action][j] for action in history)
                   for j in range(len(labels))]
        return c*weights[0], sum(w*v for w, v in zip(weights[1:], patterns.values()))

    def fixed(seq):
        loss = 0
        for outcomes in product(range(t+1), repeat=d):
            history = tuple(sorted(zip(seq, outcomes)))
            loss += min(masses(history))
        return loss, sum(actions[mask] for mask in seq), seq

    @lru_cache(None)
    def adaptive(history):
        a, b = masses(history)
        left = d-len(history)
        if not left:
            return min(a, b), 0, 0
        choices = []
        for mask, cost in actions.items():
            children = [adaptive(tuple(sorted((*history, (mask, j)))))
                        for j in range(t+1)]
            loss = sum(child[0] for child in children)
            charge = cost*(a+b)*48**(left*t)+sum(child[1] for child in children)
            choices.append((loss, charge, mask))
        return min(choices)

    denominator = 2*c*48**4
    loss, uses, seq = min(fixed(seq) for seq in product(actions, repeat=d))
    fixed_row = (*counts, 4, d, 1, seq[0], 1-F(loss, denominator), uses)
    loss, expected, first = adaptive(())
    adaptive_row = (*counts, 4, d, 2, first, 1-F(loss, denominator), F(expected, denominator))
    masses.cache_clear()
    adaptive.cache_clear()
    return fixed_row, adaptive_row


def load(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        data = list(csv.reader(stream))
    assert len(data) == count+1 and data[0] == columns.split()
    return iter(data[1:])


def check(details):
    hits = 0
    misses, unresolved = [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    def compare(table, case, expected):
        test(case, "all fields", next(table) == list(map(str, expected)))
        if details:
            print(*expected)

    theory = load("limits.csv", "menu D h_start h_end lower_sum upper_sum", 42)
    results = load("batches.csv", "N z primes composites T d kind first_mask score sites", 70)
    menus = ((1, 0, 1), (1, 1, 1), (1, 2, 1), (2, 0, 2), (2, 2, 2),
             (2, 4, 2), (2, 4, F(3, 2)))
    unblurred = (F(1, 2), F(2, 3), F(3, 4), F(3, 4), F(5, 6), F(7, 8), F(5, 6))
    scale = UNIT*STEPS
    bounds = {}
    for menu, (tau, twice, cap) in enumerate(menus, 1):
        previous = None
        for j in (0, 1, 2, 4, 8, 16):
            d = F(j, 16)
            result = limits(tau, twice, cap, j)
            case = menu, d
            compare(theory, case, (*case, *result))
            h0, h1, low, high = result
            bounds[menu, j] = low, high
            test(case, "bounds", scale//2 <= low <= high <= scale and (high-low)*10000 < scale)
            if previous is None:
                test(case, "unblurred", low <= unblurred[menu-1]*scale <= high)
            else:
                test(case, "blur order", low <= previous[0] and high <= previous[1])
            previous = low, high
            if menu in (2, 3, 5, 6):
                a, b = bounds[menu-1, j]
                test(case, "report order", low >= a and high >= b)
            if twice == 2*tau:
                test(case, "one photon", h0 == min(tau-2*d, cap)
                     and h1 == min(tau-8*d, cap))

    def greater(case, name, left, right):
        if left[0] > right[1]:
            test(case, name, True)
        elif left[1] <= right[0]:
            test(case, name, False, True)
        else:
            unresolved.append((case, name))

    target = (F(3*scale, 5),)*2
    greater(3, "above 3/5", bounds[3, 2], target)
    greater(2, "below 3/5", target, bounds[2, 2])
    greater(6, "beats 5", bounds[6, 4], bounds[5, 4])

    def validate(row, grids):
        n, _, p, c, total, d, kind, mask, score, cost = row
        case = n, total, d, kind
        compare(results, case, row)
        width = 8 if not kind else 4
        test(case, "ranges", p > 0 and c > 0 and 0 < mask < 2**width
             and F(1, 2) <= score <= 1 and d <= cost <= d*sites(grids, range(width)))

    gain = {2: False, 4: False}
    for start in (128, 256, 1024, 8192, 65536):
        counts, grids, hist = classroom(start)
        scores = {}
        for photons in (8, 16):
            for d in (1, 2, 4, 8):
                row = broad(counts, grids, hist, photons, d)
                validate(row, grids)
                scores[photons, d] = row[8]
            test((start, photons), "two beat one", scores[photons, 2] > scores[photons, 1], True)
            test((start, photons), "eight beat two", scores[photons, 8] > scores[photons, 2], True)
        test(start, "more photons", scores[16, 8] > scores[8, 8], True)
        for d in (1, 2, 4):
            fixed, adaptive = optimized(counts, grids, hist, d)
            validate(fixed, grids)
            validate(adaptive, grids)
            test((start, d), "feedback", adaptive[8] >= fixed[8])
            if d == 1:
                initial = adaptive[8]
                test(start, "one report", fixed[7:] == adaptive[7:])
            else:
                gain[d] |= adaptive[8] > fixed[8]
                test((start, d), "report order", fixed[8] >= last_fixed and adaptive[8] >= last_adapt)
            last_fixed, last_adapt = fixed[8], adaptive[8]
            if d == 4:
                test(start, "singleton", fixed[7].bit_count() == adaptive[7].bit_count() == 1)
                test(start, "adaptive four beat one", adaptive[8] > initial, True)
    for d in (2, 4):
        test(d, "some strict feedback gain", gain[d], True)
    print("385 checked 42 limiting scores and 70 exact photon schedules.")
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
