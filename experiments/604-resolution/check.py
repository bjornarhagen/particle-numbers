"""Replay via covering balls, adjacent parities and characteristic rectangles."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name, headers):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == headers.split()
        return [tuple(map(Q, row)) for row in reader]


def packing(m):
    radius = (m-1)//4
    flips = [set(c) for k in range(radius+1) for c in combinations(range(m), k)]
    covered = set()
    chosen = []
    for tail in product((0, 1), repeat=m-1):
        bits = (0, *tail)
        if bits in covered:
            continue
        chosen.append(bits)
        for mask in flips:
            changed = tuple(1-b if i in mask else b for i, b in enumerate(bits))
            covered.add(changed)
            covered.add(tuple(1-b for b in changed))
    assert len(covered) == 2**m
    assert len(chosen)*2*sum(comb(m, k) for k in range(radius+1)) >= 2**m
    distance = m
    for x, y in combinations(chosen, 2):
        h = sum(a != b for a, b in zip(x, y, strict=True))
        distance = min(distance, h, m-h)
    assert 4*distance >= m
    transitions = set()
    for x in chosen:
        walk = [2*b-1 if i % 2 == 0 else 1-2*b
                for i, b in enumerate(bit for bit in x for _ in range(2))]
        assert all(abs(sum(walk[:k])) == k % 2 for k in range(2*m+1))
        # A product across consecutive opposite-sign pairs specifies
        # whether the two bits change. Reconstruct the original word.
        edges = tuple(x[k] != x[k-1] for k in range(m))
        restored = [0]
        for edge in edges[1:]:
            restored.append((restored[-1]+edge) % 2)
        assert tuple(restored) == x
        transitions.add(edges)
    assert len(transitions) == len(chosen)
    return m, 2**(m-1), len(chosen), distance, 1, len(transitions)


def short_time():
    # Bootstrap |v| <= 2/n and |C-1| <= 1/10.
    t, inv, c = Q(1, 32), Q(1, 2), Q(11, 10)
    force = 1+2*c*c+16*(2*inv)**2
    assert force <= 20 and 1+20*t*t < 2
    assert ((c+c*c)*5*t*t+8*c)/2 < 5 and 5*(inv*t)**2 < Q(1, 10)
    # D(s^2)(t) = t^4/12. C=1+h. Bound h+2D(v_free^2).
    residual = (c+c*c)*5+2*c*3*20+2*5*inv**2
    assert residual/12 < 13
    assert 2*(2*13+25*inv**2) < 66


def cones():
    for k, extra, mode in product(range(7), (0, 2), (0, 1)):
        n = (3072 << k)+extra
        q = 2 if mode else 2 << k
        t = Q(48*q, n)
        # Only opposite-parity off-diagonal rectangles contribute.
        rectangles = sum((b-a) % 2 for a, b in combinations(range(q), 2))
        leading = rectangles*Q(48, n*n)**2
        assert leading == t*t/(4*n*n) and t <= Q(1, 32)
        radius = 66*t**4/(n*n)
        scaled = (leading-radius)*n**(4 if mode else 2)
        assert scaled > (1600 if mode else Q(1, 25000))
        yield n, mode, q, t, leading, radius, scaled


def verify(details):
    tests = read("tests.csv", "m classes kept distance primitive adjacent")
    controls = read("controls.csv", "n mode q time leading radius scaled")
    assert tests == [packing(m) for m in range(2, 14)]
    short_time()
    assert controls == list(cones())
    if details:
        print("Largest accepted code", max(int(r[2]) for r in tests))
        print("Smallest scaled lower bounds",
              *(float(min(r[-1] for r in controls[i::2])) for i in range(2)))
    print("604 verified 12 code tables and 28 short-time bounds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
