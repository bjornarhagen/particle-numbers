"""296. Recompute the finite experiments by direct likelihoods and first-stop weights."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def read(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        yield from reader


def sieve(last):
    numbers = set(range(2, last+1))
    for i in range(2, isqrt(last)+1):
        numbers.difference_update(range(i*i, last+1, i))
    return numbers


def mixtures(details):
    q = 127
    primes = sieve(q-1)
    table = read("mixtures.csv", "inputs width per_class mean_squared_difference best_success")
    misses = []
    for w in (15, 31):
        sums = {k: 0 for k in (1, 2, 4, 8, 16, 24)}
        pairs = list(zip(sorted(primes-{2}), sorted(set(range(3, q, 2)) - primes)))[:24]
        assert len(pairs) == 24
        for x in range(q):
            support = [set((n*x+d) % q for d in range(-w//2+1, w//2+1)) for n in range(q)]
            for y in range(q):
                a = b = 0
                for k, (p, c) in enumerate(pairs, 1):
                    a += y in support[p]
                    b += y in support[c]
                    if k in sums:
                        sums[k] += max(a, b)
        for n, total in sums.items():
            kind, width, size, square, best = next(table)
            assert (kind, int(width), int(size)) == ("odd", w, n)
            score = Q(total, 2*n*w*q)
            assert Q(best) == score and Q(square) == Q(2*(q-w), w*n)
            assert (score-Q(1, 2))**2 <= Q(square)/16
            if n == 1 and score <= Q(85, 100) or n == 24 and w == 31 and score >= Q(61, 100):
                misses.append((n, w))
            if details:
                print("width", w, "per class", n, "best", float(score))
            assert all((1+q)*p % q == p for p, c in pairs[:n])
            assert next(table) == ["repeat", str(w), str(n), "0", "1/2"]
    assert next(table, None) is None
    return misses


def sequential(details):
    table = read("sequential.csv", "group size count_error label_error mean_reads")
    primes = sieve(1030)
    assert 257 in primes
    for j in range(1, 5):
        group, size, count, label, cost = next(table)
        population = range(4**(j-1)+1, 4**j+1)
        assert (int(group), int(size)) == (j, len(population))
        p = Q(33, 257)
        remaining, wrong, reads = 1, 0, 0
        for k in range(1, j+1):
            period = 4**k
            mislabeled = 0
            for n in population:
                c = (n-1) % period + 1
                assert (n-c) % 257 != 0 if k < j else n == c
                mislabeled += (n in primes) != (c in primes)
            # At an early stage multiplication by n-c permutes the prime
            # grid, so one validation passes with probability p.
            stop = remaining*p**(k+3) if k < j else remaining
            reads += stop*(4*k+k*(k+1)//2)
            wrong += stop*Q(mislabeled, len(population))
            if k < j:
                remaining -= stop
        assert Q(count) == 1-remaining < Q(1, 3000)
        assert Q(label) == wrong and Q(cost) == reads
        if details:
            print("group", j, "wrong count", float(Q(count)), "wrong label", float(wrong))
    assert 1030 % 4 == 2 == 1030 % 257 and 1030 not in primes and 2 in primes
    assert next(table) == ["1030_only", "1", "1", "1", "5"]
    assert next(table, None) is None


def costs():
    rows = read("costs.csv", "stages last_count max_reads adverse_bound independent_bound")
    for j, row in zip(range(1, 9), rows, strict=True):
        stage, last, reads, adverse, independent = map(Q, row)
        assert stage == j and last == 4**j and reads == 4*j+j*(j+1)//2
        assert adverse == (1-Q(1, 4)**(j-1))/192
        assert independent == (1-Q(1, 8)**(j-1))/3584
        if j == 4:
            assert reads < 30


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = mixtures(details)
    sequential(details)
    costs()
    print("296 checked 24 mixtures, five groups and eight budgets. Misses", misses)
