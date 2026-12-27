"""350. Independent angular bounds and signed sums for exact comparisons."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import accumulate
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
NAMES = "none equality fixed binary full".split()


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, key, name, agrees, passed):
        if not agrees:
            self.open.append((key, name))
        elif not passed:
            self.misses.append((key, name))
        else:
            self.hits += 1


def load(name, header, count):
    with (BASE/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()+NAMES
        rows = list(table)
    assert len(rows) == count
    return iter(rows)


def angles(n):
    # For k=2c, h/n = sqrt(k²+4)/k - sqrt(n²+1)/n.
    # Bound each square root to one unit of the same integer scale.
    scale2 = 1 << 160
    target = isqrt((n*n+1)*scale2)
    left, middle, right = 2*n-1, 2*n, 2*n+1
    assert (middle**2+4)*n*n == (n*n+1)*middle**2
    assert isqrt((left**2+4)*scale2)*n > (target+1)*left
    assert (isqrt((right**2+4)*scale2)+1)*n < target*right


def labels(start):
    cutoff = 0
    while 1 << (cutoff+1)**2 <= start**10:
        cutoff += 1
    trial = []
    for i in range(2, isqrt(2*start)+1):
        if all(i % d for d in trial if d*d <= i):
            trial.append(i)
    small = [d for d in trial if d <= cutoff]
    rest = trial[len(small):]
    p = rest[0]
    assert p % 2 and start > 2*p
    counts = []
    for n in range(start, 2*start):
        if any(n % d == 0 for d in small):
            continue
        prime = True
        for d in rest:
            if d*d > n:
                break
            if n % d == 0:
                prime = False
                break
        angles(n)
        # The sign of sin(2πn/p) distinguishes the two open semicircles.
        side = (2*n)//p % 2
        direction = 0 if n % p == 0 else 1-2*side
        assert direction or not prime
        counts.append((n, prime, direction))
    return cutoff, p, counts


def scores(items, positives, negatives):
    # Begin with a composite decision everywhere. Predicting prime
    # in any set of cells adds the signed weight of their union.
    weights = [negatives if prime else -positives for _, prime, _ in items]
    u = sum(prime for _, prime, _ in items)
    v = len(items)-u
    baseline = v*positives
    difference = sum(weights)
    assert difference == u*negatives-baseline
    none = baseline+max(0, difference)
    lower = [w if sign == 1 else 0 for w, (_, _, sign) in zip(weights, items)]
    upper = [w if sign == -1 else 0 for w, (_, _, sign) in zip(weights, items)]
    off_zero = sum(lower)+sum(upper)
    equality = baseline+max(0, difference, off_zero, difference-off_zero)
    fixed = baseline+max(0, difference, sum(lower), difference-sum(lower))

    # A positive reading means a lower-half count below c, or
    # an upper-half count above c. Take strict prefixes and suffixes.
    before = list(accumulate(lower, initial=0))
    after = list(accumulate(reversed(upper), initial=0))[::-1]
    gaps = [a+b for a, b in zip(before, after)]
    binary = baseline+max(0, difference, max(gaps), difference-min(gaps))
    full = binary
    for a, b, tie in zip(before, after[1:], weights):
        positive = a+b
        negative = difference-tie-positive
        # A nontrivial choice among three cells is a singleton
        # or its complement. The two constant choices are in binary.
        best = max(positive, negative, tie, difference-positive,
                   difference-negative, difference-tie)
        full = max(full, baseline+best)
    return (u, v, none, equality, fixed, binary, full)


def measure(start, gates, blocks, tests, details):
    z, p, items = labels(start)
    primes = sum(prime for _, prime, _ in items)
    composites = len(items)-primes
    zero = sum(not sign for _, _, sign in items)
    denominator = 2*primes*composites
    size = 1
    while (size+1)**4 <= start:
        size += 1

    parts = [[] for _ in range(size)]
    for item in items:
        # Largest j with floor(j*N/size) <= n-N.
        j = ((item[0]-start+1)*size-1)//start
        parts[j].append(item)
    totals = [0]*7
    block_ok = True
    for j, part in enumerate(parts):
        row = scores(part, primes, composites)
        totals = [a+b for a, b in zip(totals, row)]
        ok = next(blocks) == list(map(str, (start, j, *row)))
        tests.record((start, j), "block fields", ok, True)
        block_ok &= ok

    both_ok = block_ok
    winners = []
    for groups, nums in [(1, scores(items, primes, composites)), (size, totals)]:
        assert tuple(nums[:2]) == (primes, composites)
        key = (start, groups)
        values = [Q(k, denominator) for k in nums[2:]]
        expected = (start, z, p, groups, primes, composites, *values)
        match = next(gates) == list(map(str, expected))
        tests.record(key, "gate fields", match, True)
        ok = match and (groups == 1 or block_ok)
        both_ok &= ok
        none, equality, fixed, binary, full = values
        winners.append(full)
        for name, result in zip(NAMES[1:], values[1:]):
            tests.record(key, name+" at least baseline", ok, result >= none)
        tests.record(key, "binary at least fixed", ok, binary >= fixed)
        tests.record(key, "full at least binary", ok, full >= binary)
        tests.record(key, "cost of ties", ok, full-binary <= Q(groups, 2*min(primes, composites)))
        if groups == 1:
            tests.record(key, "direct equality", ok, equality == Q(composites+zero, 2*composites))
        if start >= 65536:
            tests.record(key, "equality beats full", ok, equality > full)
        if details:
            print("N", start, "groups", groups, "zero", zero,
                  *(f"{name} {float(score):.8%}" for name, score in zip(NAMES, values)))
    tests.record(start, "strict gain with block", both_ok, winners[1] > winners[0])


def check(details):
    gates = load("gates.csv", "N z p groups primes composites", 8)
    blocks = load("blocks.csv", "N block primes composites", 56)
    tests = Tests()
    for start in (1024, 8192, 65536, 524288):
        measure(start, gates, blocks, tests, details)
    assert next(gates, None) is None and next(blocks, None) is None
    assert tests.hits+len(tests.misses)+len(tests.open) == 132
    print("350 checked 8 comparisons of five observations and 56 block rows.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve disagreements before interpreting the affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
