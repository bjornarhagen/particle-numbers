"""321. Verify exact tables from the budget formula and signed interval sums."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path

M = 1 << 18
POSITION = Q(2, 4) + Q(1, 4**4) + Q(2, 4**9)
DIGITS = tuple(int(format(i, "09b"), 4) for i in range(512))


def table(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for row in reader:
            yield tuple(map(Q, row))


def verify(rows, expected, details):
    actual = next(rows, None)
    assert actual == expected, ("Unresolved table disagreement", expected, actual)
    if details:
        print(*actual)


def budgets(details):
    rows = table("budgets.csv", "s cap budget enter mean_reports hit accuracy cap_accuracy")
    for s in (Q(0), Q(1, 8), Q(1, 2), Q(1)):
        for m in (4, 8):
            limit = 1-(1-s)**m
            for k in (0, Q(1, 2), 1, 2, 4):
                h = min(limit, s*k)
                enter = h/limit if s else 0
                mean = h/s if s else 0
                accuracy = (1+h)/2
                verify(rows, (s, m, k, enter, mean, h, accuracy, (1+limit)/2), details)
                assert 0 <= mean <= k and 0 <= enter <= 1
                if (s, m, k) == (Q(1, 8), 8, 4):
                    assert accuracy == Q(3, 4)
                if (s, m, k) == (Q(1, 2), 4, 2):
                    assert accuracy == Q(31, 32) and mean == Q(15, 8)
    assert next(rows, None) is None


def populations(n):
    z = {64: 7, 256: 8}[n]
    assert 2**(z*z) <= n**10 < 2**((z+1)**2)
    composites = {a*b for a in range(2, isqrt(2*n-1)+1)
                  for b in range(a, (2*n-1)//a+1) if a*b >= n}
    primes = set(range(n, 2*n))-composites
    screened = {x for x in composites if gcd(x, 210) == 1}
    return primes, screened


def base(x):
    offset = M*((x*POSITION) % 1)
    assert offset.denominator == 1
    return int(offset)


def witnesses(n, primes, screened):
    p, other, c = {64: (101, 109, 121), 256: (269, 277, 289)}[n]
    assert p in primes and other in primes and c in screened
    assert all(x in DIGITS for x in (20*1024+64, 16, 16*1024+21, 4*1024))
    left = (base(p)+20*1024+64) % M
    right = (base(c)+16) % M
    assert left-right == 8 and left//16 == right//16
    left = (base(other)+16*1024+21) % M
    right = (base(c)+4*1024) % M
    assert (right-left) % M == 3
    # Check every count, including pairs within a single class.
    points = sorted(((base(x)+r) % M, x) for x in primes | screened for r in DIGITS)
    circle = points[1:]+[(points[0][0]+M, points[0][1])]
    smallest = M
    for (j, x), (k, y) in zip(points, circle):
        if x != y:
            assert j//4 != k//4
            smallest = min(smallest, k-j)
    assert smallest == 3 and smallest-Q(1, 3) == Q(8, 3)


def resolutions(n, primes, screened, rows, details):
    a, b = len(primes), len(screened)
    scale = a*b*len(DIGITS)
    previous = Q(0)
    for places in range(10):
        bins = 1 << (2*places)
        counts = {}
        for i, group in enumerate((primes, screened)):
            for x in group:
                offset = base(x)
                for r in DIGITS:
                    index = ((offset+r)*bins//M) % bins
                    counts.setdefault(index, [0, 0])[i] += 1
        shared = positive = best = 0
        # Include bins absent from both classes in the uniform half of the mix.
        mixed = (bins-len(counts))*scale
        for u, v in counts.values():
            shared += u > 0 and v > 0
            l, h = u*b, v*a
            positive += max(l-h, 0)
            best += max(l, h)
            mixed += max(l*bins+scale, h*bins+scale)
        tv = Q(positive, scale)
        score = Q(best, 2*scale)
        half = Q(mixed, 4*bins*scale)
        verify(rows, (n, places, a, b, shared, tv, score, half), details)
        assert score == (1+tv)/2 and half == (1+tv/2)/2
        assert previous <= tv <= 1 and (tv == 1) == (places >= 8)
        assert (shared == 0) == (places >= 8)
        if places == 0:
            assert tv == 0
        previous = tv


def interval_mass(sources, width, shifts):
    # Signed intervals have constant height between consecutive endpoints.
    jumps = Counter()
    initial = 0
    for x, weight in sources.items():
        for shift, factor in shifts:
            start = (x+shift) % M
            end = start+width
            value = weight*factor
            jumps[start] += value
            jumps[end % M] -= value
            if end >= M:
                initial += value
    height, previous = initial, 0
    positive = negative = 0
    for x in sorted(jumps)+[M]:
        area = height*(x-previous)
        positive += max(area, 0)
        negative += min(area, 0)
        height += jumps[x]
        previous = x
    assert height == initial and positive == -negative
    return positive


def jitter(n, primes, screened, rows, details, misses):
    sources = Counter()
    for group, weight in ((primes, len(screened)), (screened, -len(primes))):
        for x in group:
            offset = base(x)
            for r in DIGITS:
                sources[(offset+r) % M] += weight
    assert sum(sources.values()) == 0
    scale = len(primes)*len(screened)*len(DIGITS)
    earlier = {}
    for k in (1, 2, 3, 4, 16, 256, 4096, M//4, M):
        hi = Q(interval_mass(sources, k, [(0, 1)]), k*scale)
        lo = Q(interval_mass(sources, k, [(0, 5), (1, 1)]), 6*k*scale)
        verify(rows, (n, k, lo, hi), details)
        assert 0 <= lo <= hi <= 1
        for old, (low, high) in earlier.items():
            if k % old == 0:
                assert lo <= low and hi <= high
        earlier[k] = lo, hi
        if k in (1, 2):
            assert lo == hi == 1
        if k == 3:
            assert lo < hi == 1
        if k == 4:
            assert hi < 1
        if k == M:
            assert lo == hi == 0
        if k == M//4:
            if n == 64 and lo <= Q(1, 10):
                misses.append("N=64 quarter-turn lower bound above .10")
            if n == 256 and hi >= Q(1, 10):
                misses.append("N=256 quarter-turn upper bound below .10")


def check(details):
    assert POSITION.denominator == M//2
    budgets(details)
    bins = table("resolution.csv", "N b primes screened shared_bins TV accuracy half_mix_accuracy")
    bounds = table("jitter.csv", "N k binned_TV upper_TV")
    misses = []
    for n in (64, 256):
        primes, screened = populations(n)
        if n == 64:
            assert screened == {121}
        witnesses(n, primes, screened)
        resolutions(n, primes, screened, bins, details)
        jitter(n, primes, screened, bounds, details, misses)
    assert next(bins, None) is None and next(bounds, None) is None
    print("321 checked 40 budgets, 20 resolutions, 18 jitter bounds and four witnesses.")
    print("Failed guesses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
