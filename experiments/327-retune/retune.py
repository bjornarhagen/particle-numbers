"""327. Optimize the menus and certify hits at one fixed radius."""
from collections import Counter
import csv
from fractions import Fraction
from itertools import product
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SETTINGS = range(2, 32)


def prime_flags(limit):
    flags = [False, False]+[True]*(limit-2)
    for p in range(2, isqrt(limit-1)+1):
        if flags[p]:
            for n in range(p*p, limit, p):
                flags[n] = False
    return flags


def populations(start):
    end = 2*start
    z = isqrt((start**10).bit_length()-1)
    prime = prime_flags(end)
    keep = [True]*end
    for p in range(2, z+1):
        if prime[p]:
            for n in range(0, end, p):
                keep[n] = False
    primes = [n for n in range(start, end) if prime[n]]
    composites = [n for n in range(start, end) if not prime[n] and keep[n]]
    return z, primes, composites


def menu(primes, composites, power):
    p, c = len(primes), len(composites)
    weights = [c]*p+[-p]*c
    labels = [n**power for n in primes+composites]
    readings = {q: [v % q for v in labels] for q in SETTINGS}
    one = pair = adaptive = None
    for q, first in readings.items():
        totals = [0]*q
        for row, weight in zip(first, weights):
            totals[row] += weight
        score = sum(max(0, a) for a in totals)
        if one is None or score > one[0]:
            one = score, q

        best = [-1]*q
        settings = [2]*q
        for r, second in readings.items():
            cells = [[0]*r for _ in totals]
            for row, column, weight in zip(first, second, weights):
                cells[row][column] += weight
            scores = [sum(v for v in line if v > 0) for line in cells]
            value = sum(scores)
            if pair is None or value > pair[0]:
                pair = value, q, r
            for row, value in enumerate(scores):
                if value > best[row]:
                    best[row] = value
                    settings[row] = r
        score = sum(best)
        if adaptive is None or score > adaptive[0]:
            adaptive = score, q, "|".join(map(str, settings))

    return (one[1], Fraction(one[0], p*c), *pair[1:], Fraction(pair[0], p*c),
            *adaptive[1:], Fraction(adaptive[0], p*c))


def adaptive_rows():
    for start in (64, 128, 256, 512, 1024, 4096, 8192):
        z, primes, composites = populations(start)
        for power, name in enumerate(("linear", "quadratic"), 1):
            yield (start, z, name, len(primes), len(composites),
                   *menu(primes, composites, power))


def frequency_bounds(n):
    # Decimal bounds for 2R(s-R) in units of 10^-48.
    unit = 10**24
    low = unit+sum(unit//10**factorial(j) for j in range(1, 5))
    high = low+1
    a = isqrt(low*low+(n*unit)**2)
    b = isqrt(high*high+(n*unit)**2)+1
    return 2*low*(a-low), 2*high*(b-high)


def time_rows():
    bounds = [frequency_bounds(n) for n in range(2, 10)]
    sectors = "P..CC..P"
    first = {}
    hits = Counter()
    for t in range(2**17):
        labels = []
        for n, (lo, hi) in enumerate(bounds, 2):
            sector = 8*t*lo//10**48
            if sector != 8*t*hi//10**48:
                raise ArithmeticError(f"Unresolved eighth for n={n}, t={t}")
            labels.append(sectors[sector % 8])
        for size in (6, 8):
            pattern = "".join(labels[:size])
            if "." not in pattern:
                first.setdefault(pattern, t)
                hits[pattern] += 1
    prime = prime_flags(10)
    for last in (7, 9):
        target = "".join("P" if prime[n] else "C" for n in range(2, last+1))
        for letters in product("PC", repeat=last-1):
            pattern = "".join(letters)
            yield last, pattern, int(pattern == target), first.get(pattern, ""), hits[pattern]


def save(name, fields, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__ == "__main__":
    save("adaptive.csv",
         "N z menu primes composites one_q one_tv pair_q1 pair_q2 pair_tv first_q next_q feedback_tv",
         adaptive_rows())
    save("times.csv", "last pattern prime first hits", time_rows())
