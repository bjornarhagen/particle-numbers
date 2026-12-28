"""Exact finite-history learning from unlabelled differences."""

import csv
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4), (1, 15, 8, 4, 12), (12, 4, 8, 15, 1))
LENGTHS = (0, 1, 2, 4, 8, 16, 32, 48)
OBS = range(-3, 4)
BLIND = tuple((d > 0)-(d < 0) for d in OBS)
HEADER = "n old current mass blind oracle template informed learn negative l1"


def weight(law, d, s):
    return law[s-d+2] if abs(s-d) <= 2 else 0


def policy(law):
    return tuple(max((-1, 0, 1), key=lambda s: (weight(law, d, s), s == base, -s))
                 for d, base in zip(OBS, BLIND, strict=True))


@lru_cache(maxsize=None)
def hits(answers):
    return tuple(sum(weight(law, d, s) for d, s in zip(OBS, answers, strict=True))
                 for law in LAWS)


def grouped(code):
    # Always in units of 1/120, including the hidden s.
    for law in LAWS:
        u = [sum(weight(law, d, s) for s in (-1, 0, 1)) for d in OBS]
        if code == 0:
            yield (u[0], u[1], u[5], u[6], sum(u[2:5]))
        elif code == 1:
            yield (u[3], u[2]+u[4], u[1]+u[5], u[0]+u[6])
        else:
            yield (u[0], u[6], sum(u[1:6]))


def buckets(n, code):
    laws = list(grouped(code))
    width = len(laws[0])
    facts = [factorial(i) for i in range(n+1)]
    powers = [[[p**i for i in range(n+1)] for p in law] for law in laws]
    total = [0]*4
    for bars in combinations(range(1, n+width), width-1):
        counts = tuple(b-a-1 for a, b in zip((0, *bars), (*bars, n+width), strict=True))
        coeff = facts[n]//prod(facts[c] for c in counts)
        masses = [coeff*prod(table[i][c] for i, c in enumerate(counts)) for table in powers]
        for j, mass in enumerate(masses):
            total[j] += mass
        yield counts, masses
    assert total == [120**n]*4


def template(n, code):
    a = 0 if code == 1 else 2
    scores = [[0, 0] for _ in LAWS]
    for _, masses in buckets(n, code):
        mixed = [masses[a]*p+masses[a+1]*q for p, q in zip(LAWS[a], LAWS[a+1], strict=True)]
        good = hits(policy(mixed))
        for old, mass in enumerate(masses):
            for swap in (0, 1):
                scores[old][swap] += mass*good[old ^ swap]
    return scores


def learn(n):
    neg, err = [0]*4, [0]*4
    scores = [[0, 0] for _ in LAWS]
    for (left, inner, outer, right, _), masses in buckets(n, 0):
        raw = (3*right, 3*(outer-right), n-3*(inner+outer), 3*(inner-left), 3*left)
        assert sum(raw) == n
        clipped = tuple(max(p, 0) for p in raw)
        # Normalization cancels in argmax.
        good = hits(policy(clipped) if n else BLIND)
        for old, mass in enumerate(masses):
            if min(raw) < 0:
                neg[old] += mass
            err[old] += mass*sum(abs(40*r-n*p) for r, p in zip(raw, LAWS[old], strict=True))
            scores[old][0] += mass*good[old]
            scores[old][1] += mass*good[old ^ 1]
    return scores, neg, err


def main():
    outputs = [], []
    for n in LENGTHS:
        mass = 120**n
        learned, negative, error = learn(n)
        ab = template(n, 1)
        cd = template(n, 2)
        for old, swap in product(range(4), range(2)):
            cur = old ^ swap
            oracle = hits(policy(LAWS[cur]))[cur]
            informed = (ab if old < 2 else cd)[old][swap]
            outputs[swap].append((n, old, cur, mass, mass*hits(BLIND)[cur], mass*oracle,
                                  ab[old][swap], informed, learned[old][swap],
                                  negative[old], error[old]))
    for name, rows in zip(["tests.csv", "controls.csv"], outputs, strict=True):
        assert len(rows) == 32
        with (ROOT/name).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(HEADER.split())
            writer.writerows(rows)
        print("656 wrote", name, len(rows))


if __name__ == "__main__":
    main()
