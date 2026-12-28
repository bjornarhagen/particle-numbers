"""Independent rooted traversal, stationary certificates, direct fresh-case rewards."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CHANGES = (2, 10, 50)
LAW = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))


def walk(edges, root):
    order = [root]
    numbers = {root: 0}
    digits = []
    pos = 0
    while pos < len(order):
        i = order[pos]
        for child in (edges[2*i], edges[2*i+1]):
            if child not in numbers:
                numbers[child] = len(order)
                order.append(child)
            digits.append(numbers[child])
        pos += 1
    code = 0
    for digit in digits:
        code = code*len(order)+digit
    return frozenset(order), code


def machines(k):
    # Terminal classes are precisely the inclusion-minimal reachable sets.
    for edges in product(range(k), repeat=2*k):
        codes = {}
        for i in range(k):
            region, code = walk(edges, i)
            codes[region] = min(code, codes.get(region, code))
        terminal = [(len(r), value) for r, value in codes.items()
                    if not any(t < r for t in codes)]
        assert terminal
        yield terminal


def decode(n, code):
    digits = tuple((code//(n**j)) % n for j in reversed(range(2*n)))
    assert min(walk(digits, i)[1] for i in range(n)) == code
    return digits


def score(n, h, code, raw):
    mass = raw[4]
    edges = decode(n, code)
    v = raw[5:5+2*n]
    assert min(v) > 0 and gcd(*v) == 1 and not any(raw[5+2*n:13])
    assert sum(v[::2]) == sum(v[1::2]) == mass
    after = Counter()
    mask = best = shift = 0
    for state in range(n):
        table = Counter()
        for regime, label, noise in product(range(2), range(-1, 2), range(-2, 3)):
            d = label-noise
            count = v[2*state+regime]*LAW[regime][noise+2]
            destination = edges[2*state+d % 2]
            after[2*destination+regime] += (100-h)*count
            after[2*destination+1-regime] += h*count
            table[d, label] += count
        best += sum(max(table[d, s] for s in (-1, 0, 1)) for d in range(-3, 4))
        votes = []
        for bias in (0, 3):
            hits = 0
            for d in range(-3, 4):
                signal = 4*d+bias
                answer = (signal > 2)-(signal < -2)
                hits += table[d, answer]
            votes.append(hits)
        if votes[1] > votes[0]:
            mask |= 1 << state
        shift += max(votes)
    assert all(after[i] == x*12000 for i, x in enumerate(v))
    assert raw[13:] == (mask, best, shift)
    return Fraction(best, 240*mass)


def verify(details):
    with (ROOT/"tests.csv").open(newline="") as first, (ROOT/"controls.csv").open(newline="") as second:
        tests, summary = csv.reader(first), csv.reader(second)
        assert next(tests) == "k H code copies mass A0 B0 A1 B1 A2 B2 A3 B3 mask correct shift".split()
        assert next(summary) == ("k H total strong orbits possible guaranteed "
                                 "bestK bestCode num den").split()
        verified = 0
        rewards = {}
        for n in range(1, 5):
            terminal = list(machines(n))
            copies = Counter(c for components in terminal for k, c in components if k == n)
            assert len(terminal) == n**(2*n)
            for h in CHANGES:
                for code, count in sorted(copies.items()):
                    raw = tuple(map(int, next(tests)))
                    assert raw[:4] == (n, h, code, count)
                    rewards[n, h, code] = score(n, h, code, raw)
                    verified += 1
                baseline = Fraction(7, 12)
                possible = guaranteed = 0
                for group in terminal:
                    beats = [rewards[k, h, c] > baseline for k, c in group]
                    possible += any(beats)
                    guaranteed += all(beats)
                candidates = [(k, c) for k, hazard, c in rewards if hazard == h]
                # Every smaller class can be embedded by adding transient states.
                k, c = max(sorted(candidates), key=lambda pair: rewards[pair[0], h, pair[1]])
                best = rewards[k, h, c]
                expected = (n, h, len(terminal), sum(copies.values()), len(copies),
                            possible, guaranteed, k, c, best.numerator, best.denominator)
                assert tuple(map(int, next(summary))) == expected
                if details:
                    print(n, h, "max", best, "witness", decode(k, c))
        assert next(tests, None) is None and next(summary, None) is None
    print("660 verified", verified, "stationary certificates and 12 exhaustive summaries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
