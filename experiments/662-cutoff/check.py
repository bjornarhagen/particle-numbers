"""Independent graph enumeration, polynomial stationarity and exact Sturm tests."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HALF = F(1, 2)


def rooted(edges, start):
    # Renumber in order of discovery, scanning even before odd.
    order = [start]
    digits = []
    cursor = 0
    while cursor < len(order):
        i = order[cursor]
        for dest in edges[2*i:2*i+2]:
            if dest not in order:
                order.append(dest)
            digits.append(order.index(dest))
        cursor += 1
    if len(digits) != len(edges):
        return None
    return tuple(digits)


def catalog(n):
    result = Counter()
    for edges in product(range(n), repeat=2*n):
        diagrams = []
        for start in range(n):
            digits = rooted(edges, start)
            if digits is None:
                break
            diagrams.append(digits)
        else:
            result[min(diagrams)] += 1
    return result


def polynomial(p):
    end = len(p)
    while end and not p[end-1]:
        end -= 1
    return tuple(p[:end])


def integer_form(p):
    # Rescale by a positive number only.
    if not p:
        return p
    den = lcm(*(x.denominator for x in p))
    row = [int(x*den) for x in p]
    g = gcd(*row)
    return tuple(x//g for x in row)


def divide(p, q):
    out = [0]*(len(p)-len(q)+1)
    while len(p) >= len(q):
        pos = len(p)-len(q)
        factor = F(p[-1], q[-1])
        out[pos] = factor
        p = polynomial(p[:pos]+tuple(x-factor*y for x, y in zip(p[pos:], q, strict=True)))
    return tuple(out), p


def value(p, x):
    return sum(y*x**i for i, y in enumerate(p))


def derivative(p):
    return tuple(i*p[i] for i in range(1, len(p)))


def changes(chain, point):
    signs = [score > 0 for p in chain if (score := value(p, point))]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def above_zero(p, lower):
    p = integer_form(polynomial(p))
    assert value(p, lower) > 0 and value(p, HALF) > 0, (p, lower)
    sequence = [p]
    next_poly = derivative(p)
    while next_poly:
        _, rem = divide(sequence[-1], next_poly)
        sequence.append(next_poly)
        next_poly = integer_form(tuple(-x for x in rem))
    assert changes(sequence, lower) == changes(sequence, HALF), (p, lower)


def thresholds():
    starts = {1: (F(0), None), 2: (F(0), None)}
    # Coefficients of 2 b_j - a_j for j successive evens, scaled by 5^j.
    a = b = [1]
    for j in range(1, 4):
        c, d = [0]*(j+1), [0]*(j+1)
        for i in range(j):
            c[i] += 3*a[i]
            d[i] += 2*b[i]
            c[i+1] += 2*b[i]-3*a[i]
            d[i+1] += 3*a[i]-2*b[i]
        a, b = c, d
        if j >= 2:
            poly = tuple(2*y-x for x, y in zip(a, b, strict=True))
            low = F(46957 if j == 2 else 119164, 10**6)
            assert value(poly, low) < 0 < value(poly, low+F(1, 10**6))
            above_zero(derivative(poly), F(0))
            starts[j+1] = (low, poly)
    return starts


def parities():
    # Derive parity frequencies from each of the three fresh labels.
    result = []
    for law in ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4)):
        counts = Counter()
        for s in (-1, 0, 1):
            for q, frequency in enumerate(law, start=-2):
                counts[(s-q) % 2] += frequency
        assert all(v % 24 == 0 for v in counts.values())
        result.append([counts[b]//24 for b in range(2)])
    return result


def determinant(matrix):
    # Signed permutations grouped by the subset of columns already used.
    n = len(matrix)
    complete = (1 << n)-1
    state = [0]*(1 << n)
    state[0] = 1
    for mask in range(complete):
        if not state[mask]:
            continue
        row = matrix[mask.bit_count()]
        left = complete ^ mask
        while left:
            bit = left & -left
            j = bit.bit_length()-1
            change = row[j]*state[mask]
            if (mask >> (j+1)).bit_count() % 2:
                change = -change
            state[mask | bit] += change
            left -= bit
    return state[-1]


def certify_weights(edges, weights, frequencies):
    size = len(edges)
    for w in weights:
        assert not any(w[size-1:])
    col_a = tuple(sum(col) for col in zip(*weights[::2], strict=True))
    col_b = tuple(sum(col) for col in zip(*weights[1::2], strict=True))
    assert col_a == col_b
    above_zero(col_a, F(0))
    # Determinant normalization and stationarity have degree at most size-1.
    # Verify them at size different integer arguments disjoint from the driver.
    for r in range(0, -size, -1):
        matrix = [[5 if i == j else 0 for j in range(size)] for i in range(size)]
        for source in range(size):
            node, regime = divmod(source, 2)
            for bit, frequency in enumerate(frequencies[regime]):
                dest = edges[2*node+bit]
                for nxt in (0, 1):
                    matrix[2*dest+nxt][source] -= frequency*(r if nxt != regime else 1-r)
        scores = [value(v, r) for v in weights]
        assert all(sum(x*y for x, y in zip(row, scores, strict=True)) == 0 for row in matrix)
        matrix[-1] = [1]*size
        assert determinant(matrix) == r*sum(scores)


def verify(details):
    boundaries = thresholds()
    frequencies = parities()
    cases = tables = 0
    with (ROOT/"tests.csv").open(newline="") as first, (ROOT/"controls.csv").open(newline="") as second:
        states, machines = csv.reader(first), csv.reader(second)
        assert next(states) == "k code i A0 A1 A2 A3 A4 A5 A6 B0 B1 B2 B3 B4 B5 B6".split()
        assert next(machines) == "k code copies tieMask".split()
        for k in range(1, 5):
            lower, factor = boundaries[k]
            graphs = catalog(k)
            ties = []
            for edges, copies in sorted(graphs.items()):
                code = sum(digit*k**j for j, digit in enumerate(reversed(edges)))
                mask = 0
                vector = []
                for i in range(k):
                    row = tuple(map(int, next(states)))
                    assert len(row) == 17 and row[:3] == (k, code, i)
                    a, b = row[3:10], row[10:]
                    vector.extend([a, b])
                    margin = polynomial([2*y-x for x, y in zip(a, b, strict=True)])
                    if factor:
                        quotient, remainder = divide(margin, factor)
                        if not remainder:
                            mask |= 1 << i
                            margin = quotient
                    above_zero(margin, lower)
                    cases += 1
                certify_weights(edges, vector, frequencies)
                assert tuple(map(int, next(machines))) == (k, code, copies, mask)
                tables += 1
                if mask:
                    ties.append((code, mask))
            if details:
                print(k, "orbits labeled ties", len(graphs), sum(graphs.values()), ties, flush=True)
        assert next(states, None) is None and next(machines, None) is None
    print("662 verified", cases, "state margins across", tables, "machines")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
