"""393. Check every gap by integer convolution, and both small site designs."""
import argparse
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, header, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert table[0] == header.split() and len(table) == count+1
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def classify(n):
    z = 0
    while 2**((z+1)**2) <= n**10:
        z += 1
    primes, composites, screened = [], [], []
    for j in range(n, 2*n):
        is_prime = all(j % k for k in range(2, isqrt(j)+1))
        if is_prime:
            primes.append(j)
        else:
            composites.append(j)
        if all(j % k for k in range(2, z+1)):
            screened.append(j)
    allowed = set(screened)
    assert all(p in allowed for p in primes)
    return z, primes, composites, [j for j in composites if j in allowed]


def convolution(n, primes, composites):
    """The coefficient at n-1+k counts pairs with p-c=k."""
    assert n < 256**3
    first = bytearray(3*n)
    second = bytearray(3*n)
    for p in primes:
        first[3*(p-n)] = 1
    for c in composites:
        second[3*(2*n-1-c)] = 1
    product = int.from_bytes(first, "little")*int.from_bytes(second, "little")
    data = product.to_bytes(3*(2*n-1), "little")
    coeff = [data[i]+256*data[i+1]+65536*data[i+2] for i in range(0, len(data), 3)]
    assert sum(coeff) == len(primes)*len(composites) and not coeff[n-1]
    return {abs(k-(n-1)) for k, count in enumerate(coeff) if count}


def sites(n, g, z, primes, composites):
    distances = convolution(n, primes, composites)
    assert all(k % g == 0 for k in distances)
    gaps = {k//g for k in distances}
    maximum = max(gaps)
    missing = next(k for k in range(1, maximum+2) if k not in gaps)
    multiple = min((k for k in gaps if k % missing == 0), default=0)
    lower = missing+bool(multiple)
    grid = 1
    while any(k in gaps for k in range(grid, maximum+1, grid)):
        grid += 1
    # Using actual counts modulo the site denominator just rotates the names.
    prime_modes = {p % (g*grid) for p in primes}
    composite_modes = {c % (g*grid) for c in composites}
    assert not prime_modes & composite_modes
    return (n, g, z, len(primes), len(composites), len(gaps), maximum, missing,
            multiple, lower, grid, len(prime_modes), len(composite_modes))


def clear_denominator(a, b):
    # (3+x)(a+bx) reduced using x^2+x=1.
    return 3*a+b, a+2*b


def cases(rows, test, details):
    for number, (p, first, second) in enumerate(((11, 12, 15), (7, 9, 10)), 1):
        working = []
        for index in range(1, 7):
            row = next(rows)
            weighted = int(index == 6)
            q = 3 if weighted else index
            key = number, q, weighted
            test(key, "case", tuple(map(int, row[:3])) == key)
            a, b, c, d = map(Fraction, row[3:7])
            if weighted:
                # Add the central weight phi to the two fifth roots.
                rhs = [(3, 1), (1, 2), (0, 0), (0, 0), (1, 2)]
                test(key, "weighted moments",
                     clear_denominator(a, b) == rhs[(first-p) % 5]
                     and clear_denominator(c, d) == rhs[(second-p) % 5])
            else:
                test(key, "grid moments",
                     (a, b, c, d) == (int(p % q == first % q), 0, int(p % q == second % q), 0))
            works = not any((a, b, c, d))
            test(key, "port condition", row[7] == str(int(works)))
            if weighted:
                test(key, "weighted design", works == (number == 2))
            elif works:
                working.append(q)
            if details:
                print(*row)
        test(number, "first grid", bool(working) and min(working) == number+2)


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

    rows = read("sites.csv", "N g z primes composites gaps maximum missing multiple "
                "lower grid prime_modes composite_modes", 60)
    for power in range(7, 17):
        for n in range(2**power-1, 2**power+2):
            z, primes, composites, screened = classify(n)
            test(n, "promises", bool(primes) and 0 < len(screened) < len(composites))
            for g, cutoff, others in ((1, 0, composites), (2, z, screened)):
                key = n, g
                expected = sites(n, g, cutoff, primes, others)
                test(key, "all fields", list(map(str, expected)) == next(rows))
                count, maximum, m, _, lower, q, left, right = expected[5:]
                cap = (n-1)//g+1
                test(key, "gaps", count >= m-1 and m <= lower <= q <= cap)
                test(key, "occupancy", 0 < left <= len(primes)
                     and 0 < right <= len(others) and left+right <= q)
                test(key, "exact", 2*m <= maximum or m == q)
                if power >= 11:
                    test(key, "twice missing", 2*m > maximum, True)
                if power == 16:
                    test(key, "above 99 percent", 100*lower > 99*cap, True)
                if n == 128:
                    test(key, "grid", q > 110 if g == 1 else q < 50, True)
                if details:
                    print(*expected)
    cases(read("cases.csv", "example sites weighted a0 a1 b0 b1 works", 12), test, details)
    print("393 checked 60 pairs of lists and 12 designs for small promises.")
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
