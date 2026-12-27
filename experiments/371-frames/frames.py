"""371. Compare launch, quadratic and finite-radius grids at exact clock settings."""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def classroom(start):
    end = 2*start
    z = isqrt(10*(start.bit_length()-1))
    prime = bytearray([1])*end
    allowed = bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for i in range(p*p, end, p):
                prime[i] = 0
            if p <= z:
                for i in range(p, end, p):
                    allowed[i] = 0
    assert z <= isqrt(end-1)
    counts = [n for n in range(start, end) if allowed[n]]
    p = sum(prime[n] for n in counts)
    c = len(counts)-p
    weights = [c if prime[n] else -p for n in counts]
    assert p > 0 and c > 0 and sum(weights) == 0
    return z, p, c, counts, weights


def accuracy(strength, p, c):
    return Fraction(1, 2)+Fraction(strength, 4*p*c)


def optimum(totals, p, c):
    best = max(totals)
    return accuracy(best, p, c), totals.count(best)


def quadratic(counts, weights, p, c):
    residues = [0]*33
    for n, weight in zip(counts, weights):
        residues[n % 33] += weight
    whole = accuracy(sum(map(abs, residues)), p, c)
    totals = []
    hits = 0
    for b in range(33):
        for a in range(33):
            bins = [0]*11
            for n, weight in zip(counts, weights):
                index, rem = divmod((a-b*n)*n % 33, 3)
                bins[index] += weight
                hits += rem == 0
            totals.append(sum(map(abs, bins)))
    return whole, *optimum(totals[:33], p, c), *optimum(totals, p, c), hits


def advance(n, radius, ticks):
    # The floor of the negative clock contribution to 33 times
    # the angle suffices, since the position numerator is integral.
    scale = 2*ticks*radius
    square = scale*scale*(radius*radius+n*n)
    root = isqrt(square)
    ceiling = root+(root*root != square)
    return scale*radius-ceiling


def menu(start, radius, wait, counts, weights, p, c):
    totals = []
    different = changes = 0
    short = radius == 1 and wait == 0
    for b in range(33):
        ticks = 33*wait+b
        data = [(n, weight, advance(n, radius, ticks) % 33, -b*n*n % 33)
                for n, weight in zip(counts, weights)]
        for a in range(33):
            bins = [0]*11
            for n, weight, shift, ideal in data:
                pos = a*n
                index = (pos+shift) % 33//3
                bins[index] += weight
                different += index != (pos+ideal) % 33//3
                if short:
                    approx, rem = divmod((pos-b*(2*n-2)) % 33, 3)
                    edge = b > 0 and rem == 0
                    assert index == (approx-edge) % 11
                    changes += index != approx
            totals.append(sum(map(abs, bins)))
    return start, radius, wait, *optimum(totals, p, c), different, changes


def save(name, columns, rows, count):
    assert len(rows) == count
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


def run():
    polynomial, radius = [], []
    for start in (128, 256, 1024, 8192):
        z, p, c, counts, weights = classroom(start)
        polynomial.append((start, z, p, c, *quadratic(counts, weights, p, c)))
        for r in (1, start, start**4):
            for w in (0, start, start**2):
                radius.append(menu(start, r, w, counts, weights, p, c))
    save("polynomial.csv", "N z primes composites whole static static_winners "
         "ideal ideal_winners edge_hits", polynomial, 4)
    save("radius.csv", "N R w score winners different backward", radius, 36)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
