"""329. Independent overlap integrals and dyadic arrow checks."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def records(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        yield from table


def groups(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    assert 2**(z*z) <= start**10 < 2**((z+1)**2)
    a, b = [], []
    for n in range(start, 2*start):
        if all(n % d for d in range(2, isqrt(n)+1)):
            a.append(n)
        elif all(n % d for d in range(2, z+1)):
            b.append(n)
    return z, a, b


def check_integrals(start, denominator, a, b):
    scale = 1 << 96
    edges = defaultdict(list)
    mass = 0
    for i, group in enumerate((a, b)):
        for n in group:
            x = 8*n
            y = x+x//denominator
            value = scale//len(group)//(y-x)
            mass += value*(y-x)
            edges[x].append((i, n, value))
            edges[y].append((i, n, -value))
    assert 0 <= 2*scale-mass <= 16*start**2

    points = sorted(edges)
    best = [mass]*len(points)
    losses = {}
    for q in range(1, 32):
        occupied = [[0]*q for _ in range(2)]
        loss = 0
        for k, (x, y) in enumerate(zip(points, points[1:])):
            for side, n, change in edges[x]:
                occupied[side][n % q] += change
            part = (y-x)*sum(map(min, *occupied))
            loss += part
            if q != 1:
                best[k] = min(best[k], part)
        losses[q] = loss

    def gap(overlap):
        return Q(mass-2*overlap, 2*scale)

    q = min(range(2, 32), key=losses.get)
    return gap(losses[1]), q, gap(losses[q]), gap(sum(best[:-1]))


def frequencies(details, misses, unresolved):
    rows = records("frequency.csv", "N z sigma primes composites alone q fixed adaptive error")
    for j in (6, 8, 10, 12, 13, 15):
        n = 2**j
        z, a, b = groups(n)
        for d in (1, 8):
            alone, q, fixed, adaptive = check_integrals(n, d, a, b)
            err = Q(8*d, n)+Q(n*n, 2**93)
            expected = [n, z, Q(1, d), len(a), len(b), alone, q, fixed, adaptive, err]
            row = next(rows)
            assert list(map(Q, row)) == expected, (row, expected)
            assert 0 <= alone <= fixed <= adaptive <= 1

            def bounds(score):
                low, high = max(0, score-err), min(1, score+err)
                assert low <= score <= high
                return low, high

            interval = list(map(bounds, (alone, fixed, adaptive)))
            if details:
                print(*row)
                print("Approximate TV intervals", *(f"[{float(x):.7f}, {float(y):.7f}]" for x, y in interval))
            if n == 32768:
                for label, left, right in (("alone < fixed", interval[0], interval[1]),
                                           ("fixed < adaptive", interval[1], interval[2]),
                                           ("adaptive < .25", interval[2], (Q(1, 4), Q(1, 4)))):
                    if left[0] >= right[1]:
                        misses.append((Q(1, d), label))
                    elif left[1] >= right[0]:
                        unresolved.append((Q(1, d), label))
    assert next(rows, None) is None


U = 2**160


def speed(n, k):
    scale = 10**120
    x = scale+10**119+10**118+10**114+10**96+1

    def endpoint(v, upper):
        r = isqrt(k*(v*U)**2//scale**2)+int(upper)
        s = isqrt(r*r+(n*U)**2)+int(not upper)
        return 2*r*n*n*U//(s+r)+int(upper)

    lo = endpoint(x, False)
    hi = endpoint(x+1, True)
    assert n*U <= lo < hi
    return lo, hi-lo


def classify(t, rate, width):
    x = t*rate % U
    err = t*width
    p = min(x, U-x)
    c = abs(x-U//2)
    if min(p, c)+err < U//8:
        return int(p > c)
    assert min(p, c)-err > U//8, ("Unresolved distance", t, rate)
    return -1


def pack(bits):
    result = 0
    for b in bits:
        if b < 0:
            return None
        result = 2*result+b
    return result


def word(code):
    return format(code, "04b").replace("0", "P").replace("1", "C")


def joint(details, misses):
    rows = records("joint.csv", "first_radius second_radius agree prime first hits")
    z, a, b = groups(100)
    labels = (101, 121, 149, 169)
    assert z == 8 and set(labels) <= set(a+b)
    expected = pack([int(n in b) for n in labels])
    assert len({Q(n*n, k) for n in labels for k in (1, 2)}) == 8
    rates = [speed(n, k) for k in (1, 2) for n in labels]
    hits = defaultdict(list)
    duplicate = set()
    for t in range(131072):
        digits = [classify(t, *r) for r in rates]
        left = pack(digits[:4])
        right = pack(digits[4:])
        if left is not None:
            duplicate.add(pack(digits[:4]*2))
            if right is not None:
                hits[left, right].append(t)
    assert 0 in duplicate and all(v//16 == v % 16 for v in duplicate)

    assert hits[0, 0][0] == 0
    missing = reversed_hits = 0
    for code in range(256):
        i, j = divmod(code, 16)
        times = hits[i, j]
        expected_row = [word(i), word(j), str(int(i == j)),
                        str(int(i == j == expected)),
                        str(times[0]) if times else "", str(len(times))]
        row = next(rows)
        assert row == expected_row, (row, expected_row)
        if details:
            print(*row)
        if i == j:
            missing += int(not times)
        elif i+j == 15:
            reversed_hits += int(bool(times))
    assert next(rows, None) is None

    # The same clock error cancels. Two independent angular errors
    # can move the difference by at most 2/32 turn on any hit.
    assert Q(1, 8)+2*Q(1, 32) < Q(1, 4)
    # Fresh offsets on [0,1] cost at most 1/(4*n) from uniform per shot.
    assert min(labels) >= 100
    total_gap = 2*2*Q(1, 4*100)
    assert (1+total_gap)/2 <= Q(505, 1000)
    prime_hits = hits[expected, expected]
    if not prime_hits:
        misses.append("Prime pair missed")
    if not missing:
        misses.append("All agreeing pairs hit")
    if not reversed_hits:
        misses.append("No reversed pair hit")
    print("Agreeing pairs missed", missing, "reversed pairs hit", reversed_hits)
    print("Prime pair ticks", prime_hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses, unresolved = [], []
    frequencies(details, misses, unresolved)
    joint(details, misses)
    print("329 checked 12 frequency rows and 256 pairs of patterns.")
    print("Failed guesses", misses)
    print("Unresolved guesses", unresolved)
