"""335. Matched digit trees and sufficient shot budgets."""
from collections import Counter
import csv
from fractions import Fraction as Q
from math import ceil, comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = [(m+1, m) for m in (4, 31, 63, 64, 65, 95, 127, 255, 511,
                            1023, 4095, 16383, 65535)]
PAIRS += [(68, 64), (80, 64), (528, 511), (1169, 1023)]


def intervals(b):
    starts = [300]
    for _ in range(b):
        starts = [4*r+bit for r in starts for bit in (0, 300)]
    return starts


def within(a, r, b, s, unit):
    # The comparison of 333 in units 1/(300·4^depth).
    # ν_a(r/unit) ≤ ν_b(s/unit) + 3/unit iff
    # left sqrt(s²+b² unit²) >= right. Use signed squares.
    r2, s2 = r*r, s*s
    left = 2*s*(4*(r2-s2)+6*unit)
    right = (4*r2*(a*a*unit-3)-(4*s2*b*b+9)*unit)*unit+s*left
    return left*abs(left)*(s2+(b*unit)**2) >= right*abs(right)


def matches(n, m, starts):
    unit = starts[0]
    j = 0
    for i, x in enumerate(starts):
        while j < len(starts) and not within(n, x, m, starts[j]+100, unit):
            j += 1
        if j == len(starts):
            return
        if within(m, starts[j], n, x+100, unit):
            if j+1 < len(starts):
                assert not within(m, starts[j+1], n, x+100, unit)
            yield i, j


def bounds(n, m, b):
    q = h = 0
    while 4**q*(n-m) < m:
        q += 1
    while 4**h*(n-m) < 4*n:
        h += 1
    old = (1-Q(1, 2**h))**(b//h)
    costs = []
    words = 0
    for t in range(1, b+1):
        words += comb(b, t-1)*2**(t-1)
        costs.append((Q(1, 2**t)+Q(2**(q+1)*words, 2**b), t))
    best, split = min(costs)
    return q, split, best, old


def branch_rows():
    grids = {b: intervals(b) for b in (3, 7, 11, 15)}
    for n, m in PAIRS:
        for b, starts in grids.items():
            k = (b+5)//6
            heavy = 0
            light_words = set()
            words = Counter()
            previous = None
            for i, j in matches(n, m, starts):
                if previous is not None:
                    a, c = previous
                    assert i > a and j > c
                    assert (i ^ a).bit_length() == (j ^ c).bit_length()
                previous = i, j
                word = starts[j]-starts[i]
                words[word] += 1
                if (i ^ j).bit_count() >= k:
                    heavy += 1
                else:
                    light_words.add(word)
            q, split, best, old = bounds(n, m, b)
            yield (n, m, b, q, sum(words.values()), heavy, len(light_words),
                   max(words.values(), default=0), split, best, old)


def density_score(limit):
    # Invert ν_n at V = (8/9)(sqrt(16+9(n-1)²)-4).
    # For V=a/(9u), the implied radius is a/(6 sqrt((9u n²-a)u)).
    u = 1 << 128
    low = high = u
    for n in range(3, limit+1):
        root = isqrt((16+9*(n-1)**2)*u*u)
        a = 8*(root-4*u)
        b = a+8
        rlo = u*a//(6*(isqrt((9*u*n*n-a)*u)+1))
        rhi = u*b//(6*isqrt((9*u*n*n-b)*u))+1
        low += 4*u-3*max(u, rhi)
        high += 4*u-3*max(u, rlo)
    lower = 10**9*low//((limit-1)*u)
    upper = 10**9*high//((limit-1)*u)
    assert lower == upper, ("Unresolved density score", limit)
    return lower


def least(test):
    if test(0):
        return 0
    end = 1
    while not test(end):
        end *= 2
    start = end//2
    while end-start > 1:
        mid = (start+end)//2
        if test(mid):
            end = mid
        else:
            start = mid
    return end


def shot_rows():
    delta = Q(1, 100)
    for limit in (8, 16, 32, 64, 128, 256, 512, 1024):
        b = 6*least(lambda a: 2**a >= 18*limit/delta)
        h = least(lambda j: 4**j >= 4*limit)
        old = least(lambda r: (limit-2)*(1-Q(1, 2**h))**(r//h) <= delta/2)
        w = Q(1, 100*4**b)
        score = density_score(limit)
        for eps in (Q(1, 8), Q(1, 4), Q(7, 16)):
            lower = least(lambda j: (2*eps)**j*(1-delta)*(limit-1) <= 1)
            free = least(lambda j: (limit-2)*(2*eps)**j <= delta)
            steps = ""
            if eps < Q(1, 6):
                first = Q(1, 8*limit)
                steps = 1+least(lambda j: 2*eps <= w*first*2**j)
            gap = Q(1, 2)-eps
            wait = 8/w
            mesh = gap/(4*wait)
            size = 1+ceil(4*limit/mesh)
            random_times = least(lambda j: size*(1-gap)**j <= delta/2)
            yield limit, eps, b, old, lower, free, steps, random_times, score


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("branches.csv", "n m b q matches many few_words peak split bound old", branch_rows())
    save("shots.csv", "M epsilon b old_b cap positions doubling times density9", shot_rows())
