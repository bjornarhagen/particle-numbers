"""365. Compare one semicircle, a fixed pair and a pair with feedback."""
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
    primes = [n for n in range(start, end) if prime[n]]
    composites = [n for n in range(start, end) if allowed[n] and not prime[n]]
    assert primes and composites
    return z, primes, composites


def menu(q, ties):
    m = q//2
    result = []
    for a in range(1, m+1):
        for r in range(q):
            cells = [0]*(3 if ties else 2)
            for i in range(q):
                k = (a*i-r) % q
                answer = 2 if ties and k == 0 else int(k > m)
                cells[answer] |= 1 << i
            assert sum(cells) == (1 << q)-1
            result.append(tuple(cells))
    return result


def sums(values):
    # Entry i sums the values at the set bits of i.
    table = [0]
    for value in values:
        table.extend([x+value for x in table])
    return table


def scores(weights, questions):
    # Use two small tables to sum any intersection in constant time.
    split = len(weights)//2
    mask = (1 << split)-1
    low = sums(weights[:split])
    high = sums(weights[split:])

    def strength(cell):
        return abs(low[cell & mask]+high[cell >> split])

    singles, fixed, adaptive = [], [], []
    for first in questions:
        singles.append(sum(strength(cell) for cell in first))
        totals = [0]*len(questions)
        best = 0
        for cell in first:
            branch = 0
            for i, second in enumerate(questions):
                value = 0
                for part in second:
                    value += strength(cell & part)
                totals[i] += value
                branch = max(branch, value)
            best += branch
        fixed.extend(totals)
        adaptive.append(best)

    events = singles, fixed, adaptive
    peaks = tuple(map(max, events))
    wins = tuple(values.count(peak) for values, peak in zip(events, peaks))
    return peaks+(sum(map(abs, weights)),), wins


def measure(tables, start):
    z, primes, composites = classroom(start)
    p, c = len(primes), len(composites)
    for q in (25, 29, 33):
        weights = [0]*q
        for n in primes:
            weights[n % q] += c
        for n in composites:
            weights[n % q] -= p
        assert sum(weights) == 0
        for ties, rows in tables.items():
            questions = menu(q, ties)
            peaks, wins = scores(weights, questions)
            rates = tuple(Fraction(1, 2)+Fraction(v, 4*p*c) for v in peaks)
            rows.append((start, z, q, p, c, len(questions), *rates, *wins))


def run():
    tables = {False: [], True: []}
    for start in (128, 256, 1024, 8192):
        measure(tables, start)
    columns = ("N z q primes composites menu single fixed adaptive whole "
               "single_winners fixed_winners adaptive_winners")
    for ties, rows in tables.items():
        name = "ties.csv" if ties else "binary.csv"
        assert len(rows) == 12
        with (HERE/name).open("w", newline="") as stream:
            table = csv.writer(stream, lineterminator="\n")
            table.writerow(columns.split())
            table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
