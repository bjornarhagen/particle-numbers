"""329. A shared unknown radius and the cost of timing errors."""
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 2**96
COUNTS = (101, 121, 149, 169)


def populations(start):
    z = isqrt((start**10).bit_length()-1)
    end = 2*start
    prime = [False, False]+[True]*(end-2)
    passed = [True]*end
    for d in range(2, max(z, isqrt(end-1))+1):
        if prime[d]:
            for n in range(d*d, end, d):
                prime[n] = False
            if d <= z:
                for n in range(d, end, d):
                    passed[n] = False
    primes = [v for v in range(start, end) if prime[v]]
    composites = [v for v in range(start, end) if passed[v] and not prime[v]]
    return z, primes, composites


def scores(primes, composites, length):
    # Work in coordinates of four times the replacement frequency.
    events = []
    for group, sign in ((primes, 1), (composites, -1)):
        for n in group:
            density = sign*(UNIT//(len(group)*length*n))
            events.append((8*n, n, density))
            events.append(((8+length)*n, n, -density))

    cells = {q: [0]*q for q in range(1, 32)}
    absolute = [0]*32
    totals = [0]*32
    previous = adaptive = 0
    for x, n, change in sorted(events):
        width = x-previous
        adaptive += max(absolute[2:])*width
        for q, row in cells.items():
            totals[q] += width*absolute[q]
            r = n % q
            updated = row[r]+change
            absolute[q] += abs(updated)-abs(row[r])
            row[r] = updated
        previous = x
    best = max(range(2, 32), key=totals.__getitem__)
    return Q(totals[1], 2*UNIT), best, Q(totals[best], 2*UNIT), Q(adaptive, 2*UNIT)


def frequency_rows():
    for start in (64, 256, 1024, 4096, 8192, 32768):
        z, a, b = populations(start)
        for length in (8, 1):
            width = Q(length, 8)
            error = 8/(start*width)+Q(8*start**2, UNIT)
            yield start, z, width, len(a), len(b), *scores(a, b, length), error


def bounds(n, scale_squared):
    # Use radius squared in units of 10^-48.
    r = 10**24+sum(10**(24-factorial(j)) for j in range(1, 5))
    low, high = scale_squared*r**2, scale_squared*(r+1)**2
    left = isqrt(low*(low+n*n*10**48))
    right = isqrt(high*(high+n*n*10**48))+1
    return 2*(left-low), 2*(right-high)


def joint_rows():
    paths = [bounds(n, scale) for scale in (1, 2) for n in COUNTS]
    first = {}
    hits = Counter()
    for t in range(2**17):
        labels = []
        for low, high in paths:
            sector = 8*t*low//10**48
            if sector != 8*t*high//10**48:
                raise ArithmeticError(f"Unresolved eighth at tick {t}")
            labels.append("P..CC..P"[sector % 8])
        if "." not in labels:
            word = "".join(labels)
            hits[word] += 1
            first.setdefault(word, t)

    _, primes, composites = populations(100)
    assert set(COUNTS) <= set(primes+composites)
    target = "".join("P" if n in primes else "C" for n in COUNTS)
    for letters in product("PC", repeat=8):
        word = "".join(letters)
        left, right = word[:4], word[4:]
        yield (left, right, int(left == right), int(left == right == target),
               first.get(word, ""), hits[word])


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("frequency.csv", "N z sigma primes composites alone q fixed adaptive error", frequency_rows())
    save("joint.csv", "first_radius second_radius agree prime first hits", joint_rows())
