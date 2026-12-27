"""335. Verify prefix trees and budgets from independent arithmetic."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def records(name, columns):
    with Path(__file__).with_name(name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == columns.split()
        yield from rows


UNIT = 2**128


def frequency_images(n, starts, base):
    def rate(top):
        root = isqrt((top*top+(n*base)**2)*UNIT**2)
        low = 2*top*(root-top*UNIT)//(base*base)
        high = 2*top*(root+1-top*UNIT)//(base*base)+1
        return low, high

    a, b, c, d = [], [], [], []
    for x in starts:
        l0, l1 = rate(x)
        h0, h1 = rate(x+1)
        assert l0 <= l1 <= h0 <= h1
        assert not d or l0 > d[-1]
        a.append(l0)
        b.append(l1)
        c.append(h0)
        d.append(h1)
    return (b, c), (a, d)


def paired(first, second, tolerance):
    starts, ends = second
    result = {}
    for i, (low, high) in enumerate(zip(*first)):
        left = bisect_left(ends, low-tolerance)
        right = bisect_right(starts, high+tolerance)
        assert 0 <= right-left <= 1
        if right > left:
            result[i] = left
    return result


def matching(n, m, b):
    base = 3*4**b
    starts = [base+3*int(format(i, "b"), 4) for i in range(2**b)]
    a, x = frequency_images(n, starts, base)
    c, y = frequency_images(m, starts, base)
    width = UNIT//(100*4**b)
    pairs = paired(a, c, width)
    assert pairs == paired(x, y, width+1), ("Unresolved interval", n, m, b)
    children = pairs
    for _ in range(b):
        parents = {}
        for i, j in children.items():
            parent = i//2
            assert parents.setdefault(parent, j//2) == j//2
            if (i ^ 1) in children:
                assert (i % 2) == (j % 2)
        children = parents
    return pairs


def depth_for(target, step):
    return next(i for i in range(64) if step*4**i >= target)


def verify_branch(n, m, b, pairs):
    q = depth_for(m, n-m)
    h = depth_for(4*n, n-m)
    old = Q(2**h-1, 2**h)**(b//h)
    size = 2**b
    words = Counter(tuple(((j >> k) & 1)-((i >> k) & 1) for k in range(b))
                    for i, j in pairs.items())
    peak = max(words.values(), default=0)
    assert peak <= 2**(q+1)
    # Count possible signed words by number of nonzero digits.
    populations = [1]
    for _ in range(b):
        populations = [a+2*c for a, c in zip(populations+[0], [0]+populations)]
    assert sum(populations) == 3**b
    costs = []
    for t in range(1, b+1):
        available = sum(populations[:t])
        costs.append(2**(b-t)+available*2**(q+1))
    split = costs.index(min(costs))+1
    bound = Q(min(costs), size)
    k = -(-b//6)
    few = {word: count for word, count in words.items() if sum(map(abs, word)) < k}
    many = len(pairs)-sum(few.values())
    assert many <= 2**(b-k)
    assert len(few) <= sum(populations[:k])
    assert sum(few.values()) <= sum(populations[:k])*2**(q+1)
    assert sum(populations[:k])**6 <= 2**(5*b)
    assert Q(len(pairs), size) <= min(bound, old)
    return (n, m, b, q, len(pairs), many, len(few), peak, split, bound, old)


def branches(details, misses):
    rows = records("branches.csv", "n m b q matches many few_words peak split bound old")
    repeated = mixed = False
    tests = [(x, x-1) for x in (5, 32, 64, 65, 66, 96, 128, 256,
                                 512, 1024, 4096, 16384, 65536)]
    tests.extend([(68, 64), (80, 64), (528, 511), (1169, 1023)])
    for n, m in tests:
        for depth in (3, 7, 11, 15):
            pairs = matching(n, m, depth)
            expected = verify_branch(n, m, depth, pairs)
            row = next(rows)
            assert tuple(map(Q, row)) == expected, (row, expected)
            if details:
                print(*row)
            if depth == 15:
                _, _, _, _, total, many, _, peak, _, bound, old = expected
                repeated |= peak > 1
                mixed |= 0 < many < total
                if bound >= old:
                    misses.append(f"{n},{m} at depth 15 does not improve the old bound")
                if n == m+1 and m >= 1023 and not total:
                    misses.append(f"{n},{m} at depth 15 has no matches")
    assert next(rows, None) is None
    if not repeated:
        misses.append("No word repeats at depth 15")
    if not mixed:
        misses.append("No row has both groups at depth 15")


def density_score(limit):
    # Bisect in r=k/(3u). Put s=4/3 and V=ν_(n−1)(s). Compare ν_n(r)≤V
    # using (s²−r²)V ≤ s²(n−1)²−r²n², then square with both signs known.
    u = 2**96
    a = (4*u)**2
    low = high = u
    for n in range(3, limit+1):
        m = n-1

        def before(k):
            left = 8*(a-k*k)
            right = 9*(a*m*m-k*k*n*n)+4*left
            assert left >= 0
            return right >= 0 and left*left*(16+9*m*m) <= right*right

        x, y = 3*u, 4*u
        assert not before(y)
        if not before(x):
            y = x
        else:
            while y-x > 1:
                pivot = (x+y)//2
                if before(pivot):
                    x = pivot
                else:
                    y = pivot
        low += 4*u-y
        high += 4*u-x
    lo, hi = [Q(value, (limit-1)*u) for value in (low, high)]
    digit = int(lo*10**9)
    assert 0 <= lo <= hi <= 1 and digit == int(hi*10**9)
    return digit, lo, hi


def minimal(count, predicate):
    assert count > 0 and predicate(count) and not predicate(count-1), count


def lift_test(eps):
    distances = []
    for earlier in (-eps, eps):
        for later in (-eps, eps):
            diff = 2*earlier-later
            distances.append(min(abs(diff+1), abs(diff-1))-abs(diff))
    if eps == Q(1, 8):
        assert 3*eps < Q(1, 2) and min(distances) > 0
    else:
        assert 3*eps > Q(1, 2) and min(distances) < 0


def verify_limits(row, limit, eps, density, h, misses):
    assert int(row[0]) == limit and Q(row[1]) == eps
    b, old, cap, positions = map(int, row[2:6])
    times = int(row[7])
    assert int(row[8]) == density
    assert b % 6 == 0 and 2**(b//6-1) < 1800*limit <= 2**(b//6)
    assert 4**(h-1) < 4*limit <= 4**h
    minimal(old, lambda j: 200*(limit-2)*(2**h-1)**(j//h) <= 2**(h*(j//h)))
    a, c = eps.numerator, eps.denominator
    minimal(cap, lambda j: 99*(limit-1)*(2*a)**j <= 100*c**j)
    minimal(positions, lambda j: 100*(limit-2)*(2*a)**j <= c**j)
    if eps == Q(1, 8):
        step = int(row[6])-1
        minimal(step, lambda j: c*2**j >= 1600*limit*a*4**b)
        assert step+1 >= cap
        if step+1 >= times:
            misses.append(f"M={limit} doubling takes at least as many shots as random times")
    else:
        assert row[6] == ""
    gap = Q(1, 2)-eps
    num, den = gap.numerator, gap.denominator
    assert Q(3, 4)*(1-2*(eps+gap/4)) >= gap > 0
    last = (12800*limit*4**b*den+num-1)//num
    minimal(times, lambda j: 200*(last+1)*(den-num)**j <= den**j)
    assert cap <= min(positions, times)
    if limit >= 128 and b >= old:
        misses.append(f"M={limit}, ε={eps} digit depth fails to improve")
    return b, old


def shots(details, misses):
    rows = records("shots.csv", "M epsilon b old_b cap positions doubling times density9")
    assert 10*6**6 < 32*5**6
    previous = None
    for power in range(3, 11):
        limit = 2**power
        density, low, high = density_score(limit)
        if previous is not None and high >= previous[0]:
            assert low >= previous[1], ("Unresolved change", limit)
            misses.append(f"M={limit} uniform score fails to decrease")
        previous = low, high
        if limit in (64, 1024):
            threshold = Q(1, 4) if limit == 64 else Q(3, 100)
            if high >= threshold:
                assert low >= threshold, ("Unresolved threshold", limit)
                misses.append(f"M={limit} uniform score at least {threshold}")
        depths = set()
        for eps in (Q(1, 8), Q(1, 4), Q(7, 16)):
            lift_test(eps)
            row = next(rows)
            depths.add(verify_limits(row, limit, eps, density, (power+3)//2, misses))
            if details:
                print(*row)
        assert len(depths) == 1
    assert next(rows, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    misses = []
    branches(options.details, misses)
    shots(options.details, misses)
    print("335 checked 68 branch rows and 24 shot budgets")
    for miss in misses:
        print("Miss", miss)
    if not misses:
        print("All predictions held")
