"""334. Arc probabilities from sorted endpoints and complete-mean moments."""
import csv
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def population(n, z):
    prime = bytearray([1])*(2*n)
    prime[0] = prime[1] = 0
    for i in range(2, isqrt(2*n)+1):
        if prime[i]:
            for j in range(i*i, 2*n, i):
                prime[j] = 0
    allowed = bytearray([1])*(2*n)
    for p in range(2, z+1):
        if prime[p]:
            for j in range(p, 2*n, p):
                allowed[j] = 0
    first = next(i for i in range(z+1, 2*n) if prime[i])
    groups = ([], [])
    for i in range(n, 2*n):
        if allowed[i]:
            groups[1-prime[i]].append(i)
    return groups, first


def counts(values, q):
    sizes = [0]*q
    for value in values:
        sizes[value % q] += 1
    return sizes


def sweep(first, second, width):
    """TV and the excess of population two inside the noise arc at zero."""
    q = len(first)
    n, m = sum(first), sum(second)
    # One lap has q*width ticks. Each error lies in [-q,q].
    period = q*width
    events = {0: 0, period: 0, q: 0, period-q: 0}
    for j, (u, v) in enumerate(zip(first, second)):
        weight = u*m-v*n
        left = (j*width-q) % period
        right = (j*width+q) % period
        events[left] = events.get(left, 0)+weight
        events[right] = events.get(right, 0)-weight
        if left > right:
            events[0] += weight
            events[period] -= weight
    last = level = tv = zero = full = 0
    for x, change in sorted(events.items()):
        area = (x-last)*level
        full += area
        tv += max(area, 0)
        if x <= q or last >= period-q:
            zero -= area
        last = x
        level += change
    assert full == level == 0
    total = 2*q*n*m
    return Q(tv, total), Q(zero, total)


def angles():
    for power in (10, 13, 16, 19):
        n = 1 << power
        z = isqrt(10*power)
        assert 2**(z*z) <= n**10 < 2**((z+1)**2)
        (primes, composites), p = population(n, z)
        psize, csize = len(primes), len(composites)
        for q in range(2, 32):
            actual = counts(primes, q), counts(composites, q)
            units = [int(gcd(i, q) == 1) for i in range(q)]
            screened = [int(all(i % d for d in range(2, z+1) if q % d == 0))
                        for i in range(q)]
            for width in (64, 16):
                tv, zero = sweep(*actual, width)
                ideal, _ = sweep(units, screened, width)
                yield (n, z, p, q, Q(1, width), psize, csize, tv, zero, ideal,
                       ideal*(psize+csize)/csize)


def powers():
    for p in (5, 7, 11, 13, 17, 19):
        for j in (1, 2):
            q = p**j
            for d in (2, 3):
                for c in range(p):
                    for skip in (0, 1):
                        label = "units" if skip else "all"
                        values = [x**d+c*x for x in range(q) if not skip or x % p]
                        roots = sum((d*x**(d-1)+c) % p == 0 for x in range(skip, p))
                        a = sum(k*k for k in counts(values, q))
                        b = sum(k*k for k in counts(values, q//p))
                        v = Q(p*a-b, (p-1)*len(values)**2)
                        yield p, j, d, c, label, len(values), roots, v


def save(name, columns, rows):
    with (BASE / name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


def run():
    save("angles.csv", "N z p q epsilon primes composites tv zero ideal adjusted", angles())
    save("powers.csv", "prime exponent degree c residues count roots mean_square", powers())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
