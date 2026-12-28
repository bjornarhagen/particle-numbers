"""Exact probability numerators for deciding with and without history."""

import csv
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HORIZONS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 15, 16, 24, 31, 32, 48, 63, 64)
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
LABELS = (-1, 0, 1)


def policy(d, use_a):
    if abs(d) >= 2:
        return 1 if d > 0 else -1
    return int(d == 0) if use_a else d


def hit_count(law, use_a):
    return sum(w for q, w in enumerate(law, -2)
               for s in LABELS if policy(s-q, use_a) == s)


def observations(law):
    return {d: sum(law[s-d+2] for s in LABELS if abs(s-d) <= 2)
            for d in range(-3, 4)}


OBS = tuple(map(observations, LAWS))
HITS = tuple((hit_count(law, True), hit_count(law, False)) for law in LAWS)


def pack(den, a, b):
    hits = sum(count*yes+(den-count)*no
               for count, (yes, no) in zip((a, b), HITS, strict=True))
    return den, a, b, hits


def histories(n):
    # Group histories by the four counts of |d|. Each mass includes
    # permutations and all signs, which cancel out of the odds.
    powers = [[[((2 if d else 1)*law[d])**i for i in range(n+1)]
               for d in range(4)] for law in OBS]
    a, b = powers
    for i in range(n+1):
        choose_i = comb(n, i)
        for j in range(n-i+1):
            choose_j = choose_i*comb(n-i, j)
            for k in range(n-i-j+1):
                l = n-i-j-k
                ways = choose_j*comb(k+l, k)
                yield (ways*a[0][i]*a[1][j]*a[2][k]*a[3][l],
                       ways*b[0][i]*b[1][j]*b[2][k]*b[3][l], i-j+k-l)


def extend_sums(values, observations):
    result = Counter()
    for u, count in values.items():
        for d, weight in observations.items():
            result[u+d] += count*weight
    return result


def tests():
    signed = [{0: 1}, {0: 1}]
    for n in range(max(HORIZONS)+1):
        if n in HORIZONS:
            den = 120**n
            votes = [[0, 0] for _ in range(10)]
            votes[1] = [den, den]
            votes[2] = [den, 0]
            for a, b, s in histories(n):
                for rule, yes in enumerate((a > 2*b, a > b, s >= 2, s > 0), 3):
                    if yes:
                        votes[rule][0] += a
                        votes[rule][1] += b
            for value, a in signed[0].items():
                b = signed[1][value]
                if a > 2*b:
                    votes[7][0] += a
                    votes[7][1] += b
            if n:
                for rule, copies in ((8, 1), (9, n)):
                    for d, a in OBS[0].items():
                        b = OBS[1][d]
                        if a**copies > 2*b**copies:
                            votes[rule][0] += a*120**(n-1)
                            votes[rule][1] += b*120**(n-1)
            for rule, pair in enumerate(votes):
                yield n, rule, *pack(den, *pair)
        signed = [extend_sums(table, law) for table, law in zip(signed, OBS)]


def controls():
    old = list(histories(8))
    for t in range(17):
        den = 2*120**(8+t)
        votes = {(mode, rule): [0, 0] for mode, rule in product(range(5), (3, 5))}
        for a, b, s in histories(t):
            for x, y, r in old:
                aa, bb = x*a, y*b
                ba, ab = y*a, x*b
                for rule, keep, clear, reverse in (
                        (3, aa > 2*bb, a > 2*b, ba > 2*ab),
                        (5, s+r >= 2, s >= 2, s-r >= 2)):
                    if keep:
                        votes[0, rule][0] += 2*aa
                        votes[0, rule][1] += 2*bb
                        votes[1, rule][0] += 2*ba
                        votes[1, rule][1] += 2*ab
                        votes[2, rule][0] += aa+ba
                        votes[2, rule][1] += bb+ab
                    if clear:
                        votes[3, rule][0] += 2*ba
                        votes[3, rule][1] += 2*ab
                    if reverse:
                        votes[4, rule][0] += 2*ba
                        votes[4, rule][1] += 2*ab
        for key, pair in votes.items():
            yield t, *key, *pack(den, *pair)


def save(name, indices, rows):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow((indices+" den onA onB correct").split())
        writer.writerows(rows)


if __name__ == "__main__":
    print("observation weights", OBS, "hits for policies A, B", HITS)
    save("tests.csv", "n rule", tests())
    save("controls.csv", "t mode rule", controls())
