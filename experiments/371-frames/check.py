"""371. Bracket the clocks independently and minimize weighted mistakes."""
import argparse
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    items = []
    for n in range(start, 2*start):
        if any(n % d == 0 for d in range(2, z+1)):
            continue
        composite = any(n % d == 0 for d in range(z+1, isqrt(n)+1))
        items.append((n, int(composite)))
    c = sum(label for _, label in items)
    p = len(items)-c
    assert min(p, c) > 0
    return z, p, c, items


def root(n, r, bits):
    # The returned integers enclose 2^bits times sqrt(n²+r²).
    target = (n*n+r*r) << (2*bits)
    lo, hi = r << bits, (r+n) << bits
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid*mid <= target:
            lo = mid
        else:
            hi = mid
    if lo*lo == target:
        hi = lo
    return lo, hi, bits


def clock(n, r, ticks, bracket):
    if not ticks:
        return 0
    scale = 2*r*ticks
    lo, hi, bits = bracket
    while True:
        lower = scale*r-((scale*hi+(1 << bits)-1) >> bits)
        upper = scale*r-((scale*lo+(1 << bits)-1) >> bits)
        if lower == upper:
            break
        lo, hi, bits = root(n, r, bits*2)
    ceiling = scale*r-lower
    assert ceiling > 0
    assert (ceiling-1)**2 < scale**2*(n*n+r*r) <= ceiling**2
    return lower


def mistakes(bins):
    return sum(min(u, v) for u, v in bins)


def best(losses, scale):
    minimum = min(losses)
    return 1-F(minimum, scale), losses.count(minimum)


def ideal(start, p, c, items):
    full = [[0, 0] for _ in range(33)]
    for n, label in items:
        full[n % 33][label] += (c, p)[label]
    scale = 2*p*c
    whole = 1-F(mistakes(full), scale)
    edges = 0
    losses, launch = [], []
    cycle = True
    for a in range(33):
        for b in range(33):
            bins = [[0, 0] for _ in range(11)]
            for n, label in items:
                unit = a*n-b*n*n
                mark = unit//3 % 11
                for w in (start, start**2):
                    cycle &= (a*n-(33*w+b)*n*n)//3 % 11 == mark
                bins[mark][label] += (c, p)[label]
                edges += unit % 3 == 0
            losses.append(mistakes(bins))
            if b == 0:
                launch.append(losses[-1])
    return (whole, *best(launch, scale), *best(losses, scale), edges), cycle


def finite(r, w, p, c, data):
    losses = []
    differs = backward = 0
    short = r == 1 and w == 0
    control = True
    for b in range(33):
        ticks = 33*w+b
        values = [(n, label, clock(n, r, ticks, bracket))
                  for n, label, bracket in data]
        for a in range(33):
            bins = [[0, 0] for _ in range(11)]
            for n, label, offset in values:
                mark = (a*n+offset)//3 % 11
                bins[mark][label] += (c, p)[label]
                differs += mark != (a*n-ticks*n*n)//3 % 11
                if short:
                    linear = (a-2*b)*n+2*b
                    shifted = b > 0 and linear % 3 == 0
                    control &= (linear//3-mark) % 11 == int(shifted)
                    backward += shifted
            losses.append(mistakes(bins))
    return (*best(losses, 2*p*c), differs, backward), control


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, case, name, agrees, passed):
        if not agrees:
            self.open.append((case, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((case, name))


def load(name, header, count):
    with (BASE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def check(details):
    grids = load("polynomial.csv", "N z primes composites whole static static_winners "
                 "ideal ideal_winners edge_hits", 4)
    radii = load("radius.csv", "N R w score winners different backward", 36)
    tests = Tests()
    for n in (128, 256, 1024, 8192):
        z, p, c, items = classroom(n)
        count = len(items)*33**2
        result, cycle = ideal(n, p, c, items)
        whole, static, positions, movie, pairs, hits = result
        row = (n, z, p, c, *result)
        matched = next(grids) == list(map(str, row))
        tests.record(n, "ideal fields", matched, True)
        tests.record(n, "ideal order", matched, F(1, 2) <= static <= movie <= whole <= 1)
        tests.record(n, "ideal winners", matched, 1 <= positions <= 33 and 1 <= pairs <= 1089)
        tests.record(n, "edge hits", matched, 0 < hits <= count)
        tests.record(n, "whole cycles", matched, cycle)
        tests.record(n, "ideal beats static", matched, movie > static)
        if details:
            print("Polynomial", *row)
        for r in (1, n, n**4):
            data = [(number, label, root(number, r, 128)) for number, label in items]
            for w in (0, n, n**2):
                case = n, r, w
                values, control = finite(r, w, p, c, data)
                score, winners, changes, backward = values
                row = (*case, *values)
                ok = next(radii) == list(map(str, row))
                both = ok and matched
                tests.record(case, "finite fields", ok, True)
                tests.record(case, "finite ranges", ok, F(1, 2) <= score <= 1
                             and 1 <= winners <= 1089 and 0 <= changes <= count
                             and 0 <= backward <= count)
                if w == 0:
                    initial, agreed = score, ok
                    tests.record(case, "includes static", both, score >= static)
                    if r == 1:
                        tests.record(case, "backward at edges", ok, control and backward > 0)
                if r == n**4:
                    tests.record(case, "same bins", both, changes == 0)
                    tests.record(case, "same optimum", both, (score, winners) == (movie, pairs))
                else:
                    tests.record(case, "different bins", both, changes > 0)
                    if w == n**2:
                        tests.record(case, "long wait beats first cycle", ok and agreed, score > initial)
                        tests.record(case, "long wait beats ideal", both, score > movie)
                if details:
                    print("Radius", *row)
    assert next(grids, None) is None and next(radii, None) is None
    assert tests.hits+len(tests.misses)+len(tests.open) == 176
    print("371 checked 4 polynomial menus and 36 finite-radius menus.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
