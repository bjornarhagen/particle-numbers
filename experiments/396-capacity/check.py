"""396. Independent rate series and exhaustive signed-setting histograms."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, isqrt, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 1 << 64
ROOT = isqrt(2*SCALE*SCALE)


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        rows = list(csv.reader(stream))
    assert len(rows) == count+1 and rows[0] == columns.split()
    assert all(len(row) == len(rows[0]) for row in rows)
    return iter(rows[1:])


def intervals(v, bits):
    if v == 1:
        return (1-bits[1], 1-bits[0]), bits
    fixed = adaptive = 0
    power = F(1)
    for m in range(1, 201):
        power *= v*v
        term = power/(2*m*(2*m-1))
        adaptive += term
        fixed += term*comb(2*m, m)/4**m
    error = power*v*v/(1-v*v)
    return (fixed, fixed+error), (adaptive, adaptive+error)


def rates(test, details):
    table = read("rates.csv", "v I C ratio fixed100 adaptive100", 8)
    log2 = sum(F(1, j*2**j) for j in range(1, 101))
    bits = log2, log2+F(1, 2**100)
    last = (0, 0, 0)
    for j in range(1, 9):
        v = F(j, 8)
        row = next(table)
        assert row[0] == str(v)
        fixed, adaptive = intervals(v, bits)
        ratio = adaptive[0]/fixed[1], adaptive[1]/fixed[0]
        for value, (lo, hi) in zip(map(int, row[1:4]), (fixed, adaptive, ratio)):
            test(j, "digits", value <= 10**8*lo <= 10**8*hi < value+1)
        for value, rate in zip(map(int, row[4:]), (fixed, adaptive)):
            if rate == bits:
                test(j, "exact ceiling", value == 100)
            else:
                test(j, "ceiling", (value-1)*rate[1] < 100*bits[0]
                     and 100*bits[1] <= value*rate[0])
        test(j, "rates", last[0] < fixed[0] and last[1] < adaptive[0]
             and fixed[1] < adaptive[0])
        if j > 1:
            test(j, "ratio increasing", last[2] < ratio[0], True)
        if j == 4:
            test(j, "half visibility", 2 < ratio[0] <= ratio[1] < F(205, 100), True)
        if j == 8:
            test(j, "full visibility", F(225, 100) < ratio[0] <= ratio[1] < F(227, 100), True)
        last = fixed[1], adaptive[1], ratio[1]
        if details:
            print(*row)


def total(x, y):
    return x[0]+y[0], x[1]+y[1]


def compare(x, y):
    a, c = x[0]-y[0], x[1]-y[1]
    if not (a or c):
        return 0
    p = SCALE*a+ROOT*c
    assert p*(p+c) > 0
    return 1 if p > 0 else -1


def winners(options):
    best, ties = (0, 0), []
    for name, pair in options.items():
        sign = compare(pair, best)
        if sign > 0:
            best, ties = pair, [name]
        elif sign == 0:
            ties.append(name)
    return best, len(ties), min(ties)


def probabilities(n, b):
    """Twice the cosine by distance to the reference on the N-mark circle."""
    laws = []
    for index in range(n*n//4):
        x, t = divmod(index, n//2)
        positive, negative = [], []
        for residue in range(n):
            delta = ((x+1)*residue-t) % n
            distance = min(delta, n-delta)
            if 4*distance == n:
                u, v = 0, 0
            elif distance in (0, n//2):
                u, v = (2 if not distance else -2), 0
            else:
                assert n == 8 and distance in (1, 3)
                u, v = 0, 2-distance
            p, q = (2*b+u, v), (2*b-u, -v)
            assert compare(p, (0, 0)) >= 0 and compare(q, (0, 0)) >= 0
            assert total(p, q) == (4*b, 0)
            positive.append(p)
            negative.append(q)
        laws.extend([positive, negative])
    return laws


def product_mass(laws, signed, m):
    a, c = 1, 0
    for index in signed:
        u, v = laws[index][m]
        a, c = u*a+2*v*c, u*c+v*a
    return a, c


def leaves(n, b, d, laws):
    values = {}
    schedules = defaultdict(lambda: (0, 0))
    mass = defaultdict(lambda: (0, 0))
    for signs in combinations_with_replacement(range(len(laws)), d):
        pair = {m: product_mass(laws, signs, m) for m in range(n)}
        best = winners(pair)[0]
        values[signs] = best
        grouped = Counter(signs)
        menu = tuple(j//2 for j in signs)
        repeats = Counter(menu)
        multiplicity = prod(comb(count, grouped[2*i]) for i, count in repeats.items())
        contribution = best[0]*multiplicity, best[1]*multiplicity
        schedules[menu] = total(schedules[menu], contribution)
        sums = tuple(multiplicity*sum(terms) for terms in zip(*pair.values()))
        mass[menu] = total(mass[menu], sums)
    assert len(schedules) == comb(len(laws)//2+d-1, d)
    assert all(row == (n*(4*b)**d, 0) for row in mass.values())
    return values, winners(schedules)


def backward(values, size, d):
    for depth in range(d-1, -1, -1):
        next_values = {}
        for known in combinations_with_replacement(range(2*size), depth):
            options = {}
            for position in range(size):
                plus = tuple(sorted((*known, 2*position)))
                minus = tuple(sorted((*known, 2*position+1)))
                options[position+1] = total(values[plus], values[minus])
            best = winners(options)
            if not depth:
                return best
            next_values[known] = best[0]
        values = next_values


def counts(test, details):
    table = read("counts.csv", "N b d denominator fixed_a fixed_c adaptive_a adaptive_c "
                 "fixed_ties fixed_first adaptive_ties adaptive_first", 16)
    for n in (4, 8):
        for b in (2, 1):
            laws = probabilities(n, b)
            previous = ((1, 0), (1, 0))
            for d in range(1, 5):
                key = n, b, d
                values, (fixed, num_f, first_f) = leaves(n, b, d, laws)
                adaptive, num_a, first_a = backward(values, len(laws)//2, d)
                code = sum((j+1) << (5*i) for i, j in enumerate(reversed(first_f)))
                scale = (4*b)**d
                expected = (*key, n*scale, *fixed, *adaptive, num_f, code, num_a, first_a)
                test(key, "all fields", list(map(str, expected)) == next(table))
                if details:
                    print(*expected)
                test(key, "range", compare(fixed, (scale, 0)) >= 0
                     and compare(adaptive, (min(n, 2**d)*scale, 0)) <= 0)
                test(key, "order", compare(adaptive, fixed) >= 0
                     and (d > 1 or adaptive == fixed))
                test(key, "monotone", all(compare(new, (4*b*a, 4*b*c)) >= 0
                     for new, (a, c) in zip((fixed, adaptive), previous)))
                previous = fixed, adaptive
                test(key, "fixed certainty", (fixed == (n*scale, 0)) == (b == 1 and d >= n-1))
                test(key, "adaptive certainty", (adaptive == (n*scale, 0)) == (b == 1 and 2**d >= n))
                if 2**d == n or (n == 8 and d == 4):
                    test(key, "adaptive gain", compare(adaptive, fixed) > 0, True)
                if key == (8, 1, 4):
                    test(key, "fixed above 75 percent", compare(fixed, (6*scale, 0)) > 0, True)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    rates(test, details)
    counts(test, details)
    print("396 checked eight pairs of sign rates and 16 exact recovery comparisons.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
