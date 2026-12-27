"""321. Exact report budgets, finite angle bins and uniform jitter."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
B = 4**9
A = B//2 + B//256 + 2


def budgets():
    for s in (F(0), F(1, 8), F(1, 2), F(1)):
        for cap in (4, 8):
            cost = hit = mass = F(0)
            for draws in product((0, 1), repeat=cap):
                ones = sum(draws)
                weight = s**ones * (1-s)**(cap-ones)
                mass += weight
                cost += weight * (draws.index(1)+1 if ones else cap)
                if ones:
                    hit += weight
            assert mass == 1
            for budget in (0, F(1, 2), 1, 2, 4):
                enter = min(1, budget/cost) if s else 0
                success = enter*hit
                yield (s, cap, budget, enter, enter*cost, success,
                       (1+success)/2, (1+hit)/2)


def populations(n):
    limit = 2*n
    prime = bytearray([1])*limit
    for p in range(2, isqrt(limit-1)+1):
        if prime[p]:
            for j in range(p*p, limit, p):
                prime[j] = 0
    cutoff = isqrt((n**10).bit_length()-1)
    allowed = bytearray([1])*limit
    for p in range(2, cutoff+1):
        if prime[p]:
            for j in range(p, limit, p):
                allowed[j] = 0
    return ([j for j in range(n, limit) if prime[j]],
            [j for j in range(n, limit) if not prime[j] and allowed[j]])


def prefixes():
    values = [0]
    for _ in range(9):
        values = [4*r+d for r in values for d in (0, 1)]
    return values


def group_bins(fine, width):
    counts = Counter()
    for j, mass in fine.items():
        counts[j//width] += mass
    return counts


def resolutions(n, fine, sizes, scale):
    np, nc = sizes
    for b in range(10):
        p, c = (group_bins(hist, 4**(9-b)) for hist in fine)
        both = len(p.keys() & c.keys())
        diff = sum(abs(p[j]*nc-c[j]*np) for j in p.keys() | c.keys())
        tv = F(diff, 2*scale)
        yield n, b, np, nc, both, tv, (1+tv)/2, (1+tv/2)/2


def jitter(n, fine, sizes, scale):
    np, nc = sizes
    delta = [0]*B
    for j, count in fine[0].items():
        delta[j] += count*nc
    for j, count in fine[1].items():
        delta[j] -= count*np
    for k in (1, 2, 3, 4, 16, 256, 4096, 65536, B):
        # The circular window ending at -1 precedes the first output bin.
        height = sum(delta[-k:])
        upper = lower = 0
        for j in range(B):
            previous = height
            height += delta[j]-delta[j-k]
            upper += abs(height)
            lower += abs(5*height+previous)
        yield n, k, F(lower, 12*k*scale), F(upper, 2*k*scale)


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    digits = prefixes()
    resolution_rows, jitter_rows = [], []
    for n in (64, 256):
        groups = populations(n)
        sizes = tuple(map(len, groups))
        fine = [Counter((x*A+r) % B for x in group for r in digits) for group in groups]
        scale = sizes[0]*sizes[1]*len(digits)
        resolution_rows.extend(resolutions(n, fine, sizes, scale))
        jitter_rows.extend(jitter(n, fine, sizes, scale))
    save("budgets.csv", "s cap budget enter mean_reports hit accuracy cap_accuracy", budgets())
    save("resolution.csv", "N b primes screened shared_bins TV accuracy half_mix_accuracy",
         resolution_rows)
    save("jitter.csv", "N k binned_TV upper_TV", jitter_rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
