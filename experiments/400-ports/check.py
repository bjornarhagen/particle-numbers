"""400. Check grid thresholds and two-site optima using independent intervals."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 100000000
PERFECT = {127: 22, 128: 22, 129: 38, 256: 76, 512: 226, 1024: 484,
           2048: 983, 4096: 2026, 8192: 4070}


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert len(table) == count+1 and table[0] == columns.split()
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def classify(n):
    z = 0
    while 2**((z+1)**2) <= n**10:
        z += 1
    p, c = [], []
    for m in range(n, 2*n):
        if all(m % i for i in range(2, z+1)):
            (p if all(m % i for i in range(2, isqrt(m)+1)) else c).append(m)
    assert p and c
    return p, c


def grid(n, p, c, rows, test, details):
    a, b = len(p), len(c)
    best = {}
    for q in range(1, (n+1)//2+1):
        mod = 2*q
        pos = Counter(m % mod for m in p)
        neg = Counter(m % mod for m in c)
        value = sum(max(b*pos[r], a*neg[r]) for r in pos.keys() | neg.keys())
        score = F(value, 2*a*b)
        assert F(1, 2) <= score <= 1
        if q in (2, 22):
            best[-q] = q, score
        for target in (75, 90, 95, 99, 100):
            if 100*score >= target:
                best.setdefault(target, (q, score))
        if score == 1 and q >= 22:
            break

    def sites(t):
        return best[t][0]

    for t in (-2, -22, 75, 90, 95, 99, 100):
        q, score = best[t]
        mod = 2*q
        yes = Counter(m % mod for m in p)
        no = Counter(m % mod for m in c)
        prime = {r for r in range(1, mod, 2) if b*yes[r] >= a*no[r]}
        mistakes = [m for m in p if m % mod not in prime]
        other = [m for m in c if m % mod in prime]
        row = n, a, b, max(0, t), q, len(mistakes), len(other), score
        test((n, t), "grid", list(map(str, row)) == next(rows))
        test((n, t), "errors", F(len(mistakes), a)+F(len(other), b) == 2*(1-score))
        if details:
            print(*row)
        if n == 129 and q == 22 and t < 0:
            test(n, "only 257", mistakes == [257] and not other and score == F(47, 48), True)
    test(n, "order", sites(75) <= sites(90) <= sites(95) <= sites(99) <= sites(100))
    test(n, "perfect", sites(100) == PERFECT[n])
    if n == 129:
        test(n, "99 percent", sites(99) == 38, True)
    if n >= 256:
        test(n, "75 percent", 8*sites(75) < n, True)
        test(n, "95 percent", 3*sites(95) < n, True)
    if n == 8192:
        test(n, "99 percent lower", 4*sites(99) > n, True)
        test(n, "99 percent upper", 10*sites(99) < 9*sites(100), True)
    return best[-2][1]


def chebyshev32(num, den):
    for _ in range(5):
        num, den = 2*num*num-den*den, den*den
    return num


@lru_cache(None)
def harmonics(bits):
    unit = 2**bits
    lo, hi = unit-unit//512, unit
    assert chebyshev32(lo, unit) < 0 < chebyshev32(hi, unit)
    while hi-lo > 1:
        m = (lo+hi)//2
        if chebyshev32(m, unit) <= 0:
            lo = m
        else:
            hi = m
    values = [(unit, unit), (lo, hi)]
    for _ in range(2, 64):
        a, b = values[-1]
        low = (2*min(a*lo, a*hi))//unit-values[-2][1]
        high = -((-2*max(b*lo, b*hi))//unit)-values[-2][0]
        assert low <= high
        values.append((low, high))
    assert values[32][0] <= 0 <= values[32][1]
    return values


def polynomial(p, c, j):
    pos = Counter((j*m) % 128 for m in p)
    neg = Counter((j*m) % 128 for m in c)
    coef = [len(c)*pos[r]-len(p)*neg[r] for r in range(128)]
    forward = [coef[r]-coef[r+64] for r in range(64)]
    reverse = [coef[-r]-coef[64-r] for r in range(64)]
    folded = [0]*64
    for k, a in enumerate(forward):
        for h, b in enumerate(reverse):
            if k+h < 64:
                folded[k+h] += a*b
            else:
                folded[k+h-64] -= a*b
    return forward, tuple(folded)


def square_bounds(coef, values, shift):
    lo = hi = 0
    for j, a in enumerate(coef):
        x, y = values[abs(j-shift)]
        lo += a*(y if a < 0 else x)
        hi += a*(x if a < 0 else y)
    return (0 if lo <= 0 <= hi else min(lo*lo, hi*hi)), max(lo*lo, hi*hi)


def estimate(info, bits):
    coef, folded = info
    root = harmonics(bits)
    real = square_bounds(coef, root, 0)
    imag = square_bounds(coef, root, 32)
    lo, hi = (F(x+y, 2**(2*bits)) for x, y in zip(real, imag))
    if not any(folded[1:]):
        assert lo <= folded[0] <= hi
        return F(folded[0]), F(folded[0])
    return lo, hi


def pair_rows(n, p, c, control, rows, test, details):
    data = {j: polynomial(p, c, j) for j in range(1, 33)}
    stored = [next(rows) for _ in range(32)]
    den = 4*len(p)*len(c)
    for bits in (256, 512, 1024, 2048):
        bounds = {j: estimate(info, bits) for j, info in data.items()}
        best = max(bounds, key=lambda j: bounds[j][1])
        winners = {j for j in data if data[j][1] == data[best][1]}
        low, high = bounds[best]
        if any(hi >= low for j, (_, hi) in bounds.items() if j not in winners):
            continue
        expected = []
        for j, (lo, hi) in bounds.items():
            k = isqrt((lo*SCALE**2)//den**2)
            if not (k*den)**2 <= lo*SCALE**2 <= hi*SCALE**2 < ((k+1)*den)**2:
                break
            expected.append((n, j, k+SCALE//2, int(j in winners), int(j == min(winners))))
        if len(expected) != 32:
            continue
        for row, record in zip(expected, stored):
            test(row[:2], "pair", list(map(str, row)) == record)
            if details:
                print(*row)
        test(n, "range", all(0 <= lo <= hi <= (den//2)**2 for lo, hi in bounds.values()))
        test(n, "winners", bool(winners))
        regular = (den*(control-F(1, 2)))**2
        test(n, "regular", not any(data[32][1][1:]) and bounds[32] == (regular, regular))
        test(n, "gain", low > regular, True)
        test(n, "below 75 percent", 16*high < den**2, True)
        if n >= 1024:
            test(n, "below 60 percent", 100*high < den**2, True)
        return
    test(n, "pair precision", False)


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

    grids = read("grids.csv", "N primes composites target q missed_primes missed_composites score", 63)
    pairs = read("pairs.csv", "N j score_scaled winner first", 288)
    for n in PERFECT:
        p, c = classify(n)
        regular = grid(n, p, c, grids, test, details)
        pair_rows(n, p, c, regular, pairs, test, details)
    print("400 checked 63 grid results and 288 two-site settings.")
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
