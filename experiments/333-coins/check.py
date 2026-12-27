"""333. Independent dyadic derivative and interval checks."""
import argparse
from bisect import bisect_left
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def records(name, columns):
    with Path(__file__).with_name(name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == columns.split()
        yield from rows


def compare(rows, expected, details):
    row = next(rows)
    assert list(map(Q, row)) == list(expected), (row, expected)
    if details:
        print(*row)


def digits(depth):
    return [int(format(x, "b"), 4) for x in range(2**depth)]


def slope(n, offset, depth):
    # In units of 2^-160 use lower and upper bounds for
    # 2(root - radius)² / root with root = sqrt(n²+radius²).
    radius = (1 << 160)+(offset << (160-2*depth))
    u = isqrt(radius**2+(n << 160)**2)
    a = ((u-radius)**2 << 33)//((u+1) << 160)
    b = ((u+1-radius)**2 << 33)//(u << 160)
    assert a == b, ("Unresolved derivative", n, offset, depth)
    return a


def cosine_bound(j, s):
    depth = (j+6)//2
    n = 1 << (2*s)
    terms = j-depth+4
    total = 0
    # t D / (2^32 4^(b+k)) equals D / 2^shift.
    shifts = [33+2*(depth+k-j) for k in range(1, terms+1)]
    assert min(shifts) >= 17
    for offset in digits(depth):
        value = slope(n, offset, depth)
        weight = 1
        for shift in shifts:
            residue = value & ((1 << shift)-1)
            distance = min(residue, (1 << shift)-residue)
            lower = max(0, (distance >> (shift-16))-1)
            weight *= 2**32-4*lower*lower
        total += weight
    mean = Q(total, 2**(depth+32*terms))
    # The power of four in t cancels that in depth except for 4^-6.
    error = Q(44, 63*4**6)
    return depth, terms, mean, error, min(1, mean+error)


def resonance(details, misses):
    rows = records("resonance.csv", "s j b K average error upper")
    pi_upper = Q(22, 7)
    assert (1-pi_upper**2/480)**2 > 2*Q(68, 100)**2
    # Check the word-count inequality used in the proof as well.
    assert 100*Q(104, 100)**100 < 2**50
    for s in (1, 2, 4, 8, 16):
        previous = None
        for j in (4, 8, 12, 16, 20, 24):
            result = cosine_bound(j, s)
            compare(rows, (s, j, *result), details)
            depth, terms, mean, error, upper = result
            assert 0 <= mean <= upper <= 1 and 0 < error < 1
            if j >= 12:
                if upper >= Q(68, 100):
                    misses.append((s, j, "Upper bound reaches .68"))
                if previous is not None and upper >= previous:
                    misses.append((s, j, "No strict decrease"))
                previous = upper
            if j == 24 and upper >= Q(1, 10):
                misses.append((s, j, "Upper bound reaches .10"))
    assert next(rows, None) is None


UNIT = 2**128


def rate(n, top, base):
    # Radius = top/base, result in units of 2^-128.
    root = isqrt((top*top+(n*base)**2)*UNIT**2)
    low = 2*top*(root-top*UNIT)//(base*base)
    high = 2*top*(root+1-top*UNIT)//(base*base)+1
    return low, high


def endpoints(n, starts, base):
    lo = [rate(n, r, base) for r in starts]
    hi = [rate(n, r+1, base) for r in starts]
    lower0, lower1 = zip(*lo)
    upper0, upper1 = zip(*hi)
    assert all(a <= b for a, b in zip(lower1, upper0))
    assert all(a < b for a, b in zip(upper1, lower0[1:]))
    return (lower1, upper0), (lower0, upper1)


def ambiguous(left, right, tolerance):
    starts, ends = right
    count = 0
    for low, high in zip(*left):
        i = bisect_left(ends, low-tolerance)
        if i < len(ends) and starts[i] <= high+tolerance:
            count += 1
    return count


def counts(m, depth):
    power = 1 << (2*depth)
    base = 3*power
    starts = [base+3*v for v in digits(depth)]
    first, wider_first = endpoints(m+1, starts, base)
    second, wider_second = endpoints(m, starts, base)
    width = UNIT//(100*power)
    inner = ambiguous(first, second, width)
    outer = ambiguous(wider_first, wider_second, width+1)
    assert inner == outer, ("Unresolved ambiguity", m, depth, inner, outer)

    # For the control all endpoints are integers in units 1/base.
    # The tolerance is 3/100 of one unit, so a gap must be zero.
    shifted = [x+base//4 for x in starts]
    control = ambiguous((shifted, [x+1 for x in shifted]),
                        (starts, [x+1 for x in starts]), 0)
    return inner, control


def overlaps(details, misses):
    rows = records("overlap.csv", "n m b h ambiguous fraction bound shifted")
    final_counts = []
    for exponent in range(1, 6):
        m = 4**exponent
        n = m+1
        h = exponent+2
        assert 4**(h-1) < 4*n <= 4**h
        previous = 1
        for b in range(2, 17, 2):
            size = 1 << b
            count, control = counts(m, b)
            fraction = Q(count, size)
            bound = Q(2**h-1, 2**h)**(b//h)
            assert 2*control == size and 0 <= fraction <= min(previous, bound)
            compare(rows, (n, m, b, h, count, fraction, bound, control), details)
            if m == 1024 and b == 4 and count != size:
                misses.append((m, b, "Some prefixes unambiguous"))
            if b == 16:
                final_counts.append(count)
                if fraction >= Q(1, 4):
                    misses.append((m, b, "Ambiguity reaches one quarter"))
            previous = fraction
    assert next(rows, None) is None
    if not any(final_counts):
        misses.append("No ambiguous prefixes at depth 16")
    print("Ambiguous prefixes at depth 16", final_counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = []
    resonance(details, misses)
    overlaps(details, misses)
    print("333 checked 30 cosine bounds and 40 overlap comparisons.")
    print("Failed guesses", misses)
