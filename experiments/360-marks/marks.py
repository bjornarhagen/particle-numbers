"""360. Count the two classroom labels by block and by mark."""
import csv
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent


def cross_out(flags, first, step):
    flags[first::step] = bytes(len(range(first, len(flags), step)))


def sieve(limit):
    flags = bytearray([1])*(limit+1)
    flags[0] = flags[1] = 0
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            cross_out(flags, p*p, p)
    return flags


def reading(start, z, steps, prime, allowed):
    q = prod(steps)
    count = min(q, start)
    blocks = [[0, 0] for _ in range(count)]
    marks = [[0, 0] for _ in range(q)]
    lit = bytearray(q)
    for p in steps:
        for i in range(0, q, p):
            lit[i] = 1

    for index, block in enumerate(blocks):
        left = start+index*start//count
        right = start+(index+1)*start//count
        for n in range(left, right):
            if allowed[n]:
                label = 1-prime[n]
                block[label] += 1
                marks[n % q][label] += 1

    primes, composites = map(sum, zip(*blocks))
    assert [primes, composites] == list(map(sum, zip(*marks)))
    denominator = 2*primes*composites

    def best(cells):
        total = sum(max(u*composites, v*primes) for u, v in cells)
        return Fraction(total, denominator)

    hits = sum(v for on, (_, v) in zip(lit, marks) if on)
    dark = sum(u for on, (u, _) in zip(lit, marks) if not on)
    assert dark == primes
    lamp = Fraction(dark*composites+hits*primes, denominator)
    rho = Fraction(prod(p-1 for p in steps), q)
    assert q-sum(lit) == q*rho
    adjusted = Fraction(1, 2)+(1-rho)*Fraction(primes+composites, 2*composites)
    return (start, z, len(steps), q, (q-1).bit_length(), primes, composites, hits,
            best(blocks), lamp, best(marks), 1-rho/2, adjusted)


def readings(prime):
    for power in (10, 13, 16, 19):
        start = 1 << power
        z = isqrt(10*power)
        allowed = bytearray([1])*(2*start)
        for p in range(2, z+1):
            if prime[p]:
                cross_out(allowed, p, p)
        steps = []
        for p in range(z+1, start):
            if prime[p]:
                steps.append(p)
                yield reading(start, z, steps, prime, allowed)
                if len(steps) == 3:
                    break


def product(values):
    """Multiply pairs of comparable size for the long complete periods."""
    while len(values) > 1:
        pairs = [values[i]*values[i+1] for i in range(0, len(values)-1, 2)]
        if len(values) % 2:
            pairs.append(values[-1])
        values = pairs
    return values[0]


def ideal(prime):
    for j in (2, 4, 6, 8, 10):
        z = 1 << j
        for end, limit in ((isqrt(z**3), Fraction(2, 3)), (z*z, Fraction(3, 4))):
            steps = [p for p in range(z+1, end+1) if prime[p]]
            q = product(steps)
            unlit = product([p-1 for p in steps])
            rounded = ((2*q-unlit)*10**9+q)//(2*q)
            yield j, z, end, len(steps), (q-1).bit_length(), rounded, limit


def save(name, columns, rows, count):
    data = list(rows)
    assert len(data) == count
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(data)


def run():
    prime = sieve(1 << 20)
    save("readings.csv", "N z j Q bits primes composites lit block lamp mark period adjusted",
         readings(prime), 12)
    save("ideal.csv", "j Z Y primes bits billionths limit", ideal(prime), 10)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
