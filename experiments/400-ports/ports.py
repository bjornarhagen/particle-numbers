"""400. Price balanced errors on equal grids and optimize two-site routing."""
import csv
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SIZES = (127, 128, 129, 256, 512, 1024, 2048, 4096, 8192)
TARGETS = (75, 90, 95, 99, 100)
SCALE = 10**8


def lists(n):
    z = isqrt((n**10).bit_length()-1)
    prime = bytearray([1])*(2*n)
    prime[:2] = bytes(2)
    allowed = prime.copy()
    for j in range(2, isqrt(2*n-1)+1):
        if prime[j]:
            prime[j*j::j] = bytes(len(range(j*j, 2*n, j)))
            if j <= z:
                allowed[j::j] = bytes((2*n-1)//j)
    yes = [m for m in range(n, 2*n) if prime[m]]
    no = [m for m in range(n, 2*n) if allowed[m] and not prime[m]]
    assert yes and no and all(allowed[m] for m in yes)
    return yes, no


def grids(n, yes, no):
    p, c = len(yes), len(no)

    def evaluate(q):
        a = [0]*q
        b = [0]*q
        for m in yes:
            a[(m//2) % q] += 1
        for m in no:
            b[(m//2) % q] += 1
        lost_p = lost_c = 0
        for i, j in zip(a, b):
            if c*i >= p*j:
                lost_c += j
            else:
                lost_p += i
        return q, lost_p, lost_c, 1-Fraction(c*lost_p+p*lost_c, 2*p*c)

    for q in (2, 22):
        yield n, p, c, 0, *evaluate(q)
    i = 0
    for q in range(1, (n+1)//2+1):
        result = evaluate(q)
        while i < len(TARGETS) and 100*result[-1] >= TARGETS[i]:
            yield n, p, c, TARGETS[i], *result
            i += 1
        if result[-1] == 1:
            break
    assert i == len(TARGETS)


def polynomials(yes, no):
    weights = [0]*128
    for m in yes:
        weights[m % 128] += len(no)
    for m in no:
        weights[m % 128] -= len(yes)
    differences = [sum(x*weights[(r+k) % 128] for r, x in enumerate(weights))
                   for k in range(128)]
    for j in range(1, 33):
        poly = [0]*64
        for k, amount in enumerate(differences):
            index = (k*j) % 128
            poly[index % 64] += amount if index < 64 else -amount
        yield tuple(poly)


@lru_cache(None)
def cosine(m, unit):
    """Enclose unit times cos(pi*m/64) by half angles."""
    if m > 64:
        return cosine(128-m, unit)
    if m > 32:
        a, b = cosine(64-m, unit)
        return -b, -a
    if m in (0, 32):
        return (unit, unit) if not m else (0, 0)
    a, b = cosine(2*m, unit)
    lo = (unit+a)*unit//2
    hi = (unit+b)*unit//2
    return isqrt(lo), isqrt(hi)+int(isqrt(hi)**2 < hi)


def bounds(poly, unit):
    lo = hi = 0
    for j, coefficient in enumerate(poly):
        if coefficient:
            u, v = cosine(j, unit)
            lo += min(coefficient*u, coefficient*v)
            hi += max(coefficient*u, coefficient*v)
    assert hi >= 0
    return max(0, lo), hi


def pairs(n, yes, no):
    polys = list(polynomials(yes, no))
    assert not any(polys[-1][1:])
    for bits in (256, 512, 1024, 2048):
        unit = 1 << bits
        intervals = [bounds(poly, unit) for poly in polys]
        best = max(range(32), key=lambda j: intervals[j][0])
        winners = [p == polys[best] for p in polys]
        if any(hi >= intervals[best][0] and not win
               for (_, hi), win in zip(intervals, winners)):
            continue
        den = unit*(4*len(yes)*len(no))**2
        rounded = [(isqrt(lo*SCALE**2//den), isqrt(hi*SCALE**2//den))
                   for lo, hi in intervals]
        if all(a == b for a, b in rounded):
            for j, (a, _) in enumerate(rounded):
                yield n, j+1, SCALE//2+a, int(winners[j]), int(j == best)
            return
    for j in range(1, 33):
        yield n, j, -1, -1, -1


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    counts, angles = [], []
    for n in SIZES:
        yes, no = lists(n)
        counts.extend(grids(n, yes, no))
        angles.extend(pairs(n, yes, no))
    save("grids.csv", "N primes composites target q missed_primes missed_composites score",
         counts, 63)
    save("pairs.csv", "N j score_scaled winner first", angles, 288)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
