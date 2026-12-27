"""327. Check overlap costs and distances to target centers independently."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def read(name, columns):
    with Path(__file__).with_name(name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == columns.split()
        yield from table


def prime(n):
    d = 2
    while d*d <= n:
        if n % d == 0:
            return False
        d += 1
    return n >= 2


def labels(n0):
    z = 0
    while 2**((z+1)**2) <= n0**10:
        z += 1
    assert 2**(z*z) <= n0**10 < 2**((z+1)**2)
    primes, composites = [], []
    for n in range(n0, 2*n0):
        if prime(n):
            primes.append(n)
        elif all(n % j for j in range(2, z+1)):
            composites.append(n)
    return z, primes, composites


def best_choices(primes, composites):
    p, c = len(primes), len(composites)

    def overlap(left, right, q):
        if not left or not right:
            return 0
        a = Counter(n % q for n in left)
        b = Counter(n % q for n in right)
        return sum(min(c*a[j], p*b[j]) for j in a.keys() & b.keys())

    def tv(loss):
        return 1-Q(loss, p*c)

    choices = list(range(2, 32))
    single, q_one = min((overlap(primes, composites, q), q) for q in choices)
    pairs, adaptive = [], []
    for q in choices:
        buckets = [([], []) for _ in range(q)]
        for side, values in enumerate((primes, composites)):
            for value in values:
                buckets[value % q][side].append(value)
        losses = [[overlap(a, b, r) for r in choices] for a, b in buckets]
        for r, column in zip(choices, zip(*losses)):
            pairs.append((sum(column), q, r))
        loss = sum(map(min, losses))
        second = [choices[row.index(min(row))] for row in losses]
        adaptive.append((loss, q, second))
    fixed, a, b = min(pairs)
    feedback, first, strategy = min(adaptive)
    assert 0 <= feedback <= fixed <= single <= p*c
    return (q_one, tv(single), a, b, tv(fixed), first,
            "|".join(str(v) for v in strategy), tv(feedback))


def verify_menus(details, misses):
    rows = read("adaptive.csv",
                "N z menu primes composites one_q one_tv pair_q1 pair_q2 pair_tv first_q next_q feedback_tv")
    for exponent in (6, 7, 8, 9, 10, 12, 13):
        n0 = 1 << exponent
        z, a, b = labels(n0)
        for name in ("linear", "quadratic"):
            one, x, pair1, pair2, y, first, branches, w = best_choices(a, b)
            expected = list(map(str, (n0, z, name, len(a), len(b), one, x,
                                      pair1, pair2, y, first, branches, w)))
            row = next(rows)
            assert row == expected, (row, expected)
            if name == "linear":
                linear = x, y, w
                if n0 <= 512:
                    assert y == 1
            else:
                assert all(h >= k for h, k in zip(linear, (x, y, w)))
            if n0 == 8192:
                if w == y:
                    misses.append((name, "No strict feedback gain at 8192"))
                if w == 1:
                    misses.append((name, "Perfect feedback at 8192"))
            if details:
                print(*row)
            a = [v*v for v in a]
            b = [v*v for v in b]
    assert next(rows, None) is None


UNIT = 1 << 128


def speed(n):
    scale = 10**120
    r = scale+10**119+10**118+10**114+10**96+1

    # Use the rationalized expression. For the lower speed take the
    # upper root at the lower radius. Reverse for the upper speed.
    def endpoint(value, upper):
        square = (n*scale)**2+value**2
        root = isqrt(square*UNIT**2//scale**2)
        divisor = (root+(not upper))*scale+value*UNIT
        return 2*value*n*n*UNIT**2//divisor+int(upper)

    lo, hi = endpoint(r, False), endpoint(r+1, True)
    assert 0 < lo < hi
    return lo, hi-lo


def target(t, rate, width):
    # Circular distances are 1-Lipschitz, including across the seam.
    value = t*rate % UNIT
    err = t*width
    for bit, gap in enumerate((min(value, UNIT-value), abs(value-UNIT//2))):
        if gap+err < UNIT//8:
            return bit
        assert gap-err > UNIT//8, ("Unresolved time", t, rate)
    return -1


def verify_times(details, misses):
    rows = read("times.csv", "last pattern prime first hits")
    # The target distances for the linear and quadratic controls
    # exceed the sums of the three allowed errors.
    assert prime(2) and prime(3) and not prime(4) and prime(5)
    assert 2+2 == 4 and 3**2+4**2 == 5**2
    assert Q(3, 8) < Q(1, 2)

    speeds = [speed(n) for n in range(2, 10)]
    records = {6: [[] for _ in range(64)], 8: [[] for _ in range(256)]}
    for tick in range(131072):
        values = [target(tick, *s) for s in speeds]
        for size, hits in records.items():
            if -1 not in values[:size]:
                code = 0
                for digit in values[:size]:
                    code = 2*code+digit
                hits[code].append(tick)
    for size, hits in records.items():
        last = size+1
        prime_word = "".join("P" if prime(n) else "C" for n in range(2, last+1))
        assert hits[0][0] == 0
        prime_first = None
        for code, times in enumerate(hits):
            pattern = format(code, f"0{size}b").replace("0", "P").replace("1", "C")
            flag = int(pattern == prime_word)
            if flag and times:
                prime_first = times[0]
            expected = [str(last), pattern, str(flag),
                        str(times[0]) if times else "", str(len(times))]
            row = next(rows)
            assert row == expected, (row, expected)
            if details:
                print(*row)
        missing = hits.count([])
        latest = max(group[0] for group in hits if group)
        print("Length", size, "missing", missing, "latest first hit", latest,
              "prime first", prime_first)
        if prime_first is None:
            misses.append((size, "Prime pattern missed"))
        if size == 6 and missing:
            misses.append("Some short patterns missed")
        if size == 8:
            if not missing:
                misses.append("All long patterns hit")
            if latest <= 2**14:
                misses.append("No first hit after 2^14 for long patterns")
    assert next(rows, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = []
    verify_menus(details, misses)
    verify_times(details, misses)
    print("327 checked 14 menu rows and 320 timing patterns.")
    print("Failed guesses", misses)
