"""350. Sweep a brightness comparison through the two classroom lists."""
import csv
from bisect import bisect_left
from fractions import Fraction
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def classroom(start, z):
    end = 2*start
    prime = bytearray([1])*end
    prime[0] = prime[1] = 0
    for d in range(2, isqrt(end-1)+1):
        if prime[d]:
            for i in range(d*d, end, d):
                prime[i] = 0
    allowed = bytearray([1])*end
    for d in range(2, z+1):
        if prime[d]:
            for i in range(d, end, d):
                allowed[i] = 0
    p = next(i for i in range(z+1, end) if prime[i])
    rows = [(i, 1-prime[i]) for i in range(start, end) if allowed[i]]
    assert 2*p < start < rows[0][0] and p % 2
    return p, rows


def sweep(rows, p, primes, composites):
    """Return local counts and numerators, always using the full list sizes."""
    def credit(cell):
        return max(cell[0]*composites, cell[1]*primes)

    # At the first half step c is below all counts. The comparison
    # is positive only in the upper half of the residue interval.
    negative, positive = [0, 0], [0, 0]
    cells = negative, positive
    direct = ([0, 0], [0, 0])
    for n, label in rows:
        j = n % p
        cells[j > p//2][label] += 1
        direct[j == 0][label] += 1
    totals = [sum(pair) for pair in zip(*cells)]
    none = credit(totals)
    equality = sum(map(credit, direct))
    binary = credit(negative)+credit(positive)
    best_tie = 0
    for n, label in rows:
        # Only this count can move at c=n. At residue zero it
        # returns to the negative cell immediately after the tie.
        j = n % p
        cells[j > p//2][label] -= 1
        single = (composites, primes)[label]
        best_tie = max(best_tie, credit(negative)+credit(positive)+single)
        cells[0 < j <= p//2][label] += 1
        binary = max(binary, credit(negative)+credit(positive))
    assert totals == [sum(pair) for pair in zip(*cells)]
    fixed = credit(negative)+credit(positive)
    return (*totals, none, equality, fixed, binary, max(binary, best_tie))


def measure(power, gates, blocks):
    start = 1 << power
    z = isqrt(10*power)
    p, rows = classroom(start, z)
    composites = sum(label for _, label in rows)
    primes = len(rows)-composites
    denominator = 2*primes*composites

    def gate(groups, totals):
        assert totals[:2] == (primes, composites)
        scores = [Fraction(k, denominator) for k in totals[2:]]
        gates.append((start, z, p, groups, primes, composites, *scores))

    gate(1, sweep(rows, p, primes, composites))
    count = isqrt(isqrt(start))
    parts = []
    left = 0
    for index in range(count):
        cut = start+(index+1)*start//count
        right = bisect_left(rows, (cut,))
        local = sweep(rows[left:right], p, primes, composites)
        parts.append(local)
        blocks.append((start, index, *local))
        left = right
    gate(count, tuple(map(sum, zip(*parts))))


def save(name, columns, rows, expected):
    assert len(rows) == expected
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow((columns+" primes composites none equality fixed binary full").split())
        table.writerows(rows)


def run():
    gates, blocks = [], []
    for power in (10, 13, 16, 19):
        measure(power, gates, blocks)
    save("gates.csv", "N z p groups", gates, 8)
    save("blocks.csv", "N block", blocks, 56)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
