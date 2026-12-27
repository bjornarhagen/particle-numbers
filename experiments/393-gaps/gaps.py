"""393. Count required sites using cross-label gaps and exact grid collisions."""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def labels(n):
    z = isqrt((n**10).bit_length()-1)
    size = 2*n
    prime = bytearray([1])*size
    prime[:2] = bytes(2)
    survivor = prime.copy()
    for p in range(2, max(z, isqrt(size-1))+1):
        if not prime[p]:
            continue
        if p <= z:
            survivor[p::p] = bytes((size-1)//p)
        prime[p*p::p] = bytes(len(range(p*p, size, p)))
    primes = [j for j in range(n) if prime[n+j]]
    composites = [j for j in range(n) if not prime[n+j]]
    assert all(survivor[n+j] for j in primes)
    yield 1, 0, primes, composites
    yield 2, z, primes, [j for j in composites if survivor[n+j]]


def differences(n, g, primes, composites):
    """Bit i records whether both labels can occur i counts apart."""
    forward = backward = 0
    for j in composites:
        forward |= 1 << j
        backward |= 1 << (n-1-j)
    gaps = 0
    for i in primes:
        gaps |= (forward >> i) | (backward >> (n-1-i))
    bits = gaps.to_bytes((n+7)//8, "little")
    scaled = bytearray((bits[k//8] >> (k % 8)) & 1 for k in range(0, n, g))
    assert not scaled[0] and sum(scaled) == gaps.bit_count()
    scaled.append(0)
    return scaled


def report(n, g, z, primes, composites):
    gaps = differences(n, g, primes, composites)
    m = gaps.index(0, 1)
    collision = next((k for k in range(m, len(gaps), m) if gaps[k]), 0)
    lower = m+int(bool(collision))
    q = next(j for j in range(1, len(gaps)) if not any(gaps[j::j]))
    assert m <= lower <= q <= (n+g-1)//g
    reference = primes[0]
    left, right = ({((j-reference)//g) % q for j in group}
                   for group in (primes, composites))
    assert left.isdisjoint(right)
    return (n, g, z, len(primes), len(composites), sum(gaps), gaps.rindex(1),
            m, collision, lower, q, len(left), len(right))


def weighted(k):
    """Normalized moment at sites 0 and ±1/5, in the basis 1,x."""
    a, b = (2, 0), (0, 1)
    for _ in range(k):
        a, b = b, (b[1]-a[0], b[0]-b[1]-a[1])
    # Add phi=1+x, then multiply by the reciprocal (2-x)/5 of 3+x.
    u, v = a[0]+1, a[1]+1
    return Fraction(2*u-v, 5), Fraction(3*v-u, 5)


def cases():
    for example, gaps in enumerate(((1, 4), (2, 3)), 1):
        for q in range(1, 6):
            a, b = (int(k % q == 0) for k in gaps)
            yield example, q, 0, a, 0, b, 0, int(a == b == 0)
        a, b = map(weighted, gaps)
        yield example, 3, 1, *a, *b, int(a == b == (0, 0))


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    results = []
    for power in range(7, 17):
        for offset in (-1, 0, 1):
            n = 2**power+offset
            for choice in labels(n):
                results.append(report(n, *choice))
    save("sites.csv", "N g z primes composites gaps maximum missing multiple "
         "lower grid prime_modes composite_modes", results, 60)
    save("cases.csv", "example sites weighted a0 a1 b0 b1 works", list(cases()), 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
