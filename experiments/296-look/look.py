"""296. Exact averages over classroom grids. No random seed is needed."""
import csv
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def mixtures():
    q = 127
    primes = [i for i in range(3, q, 2) if prime(i)]
    others = [i for i in range(3, q, 2) if not prime(i)]
    for w in (15, 31):
        for size in (1, 2, 4, 8, 16, 24):
            p = primes[:size]
            assert len(p) == len(others[:size]) == size
            for name, c in (("odd", others[:size]), ("repeat", [(q+1)*n for n in p])):
                diff = [0]*(q*q)
                for label, group in ((1, p), (-1, c)):
                    for n in group:
                        assert prime(n) == (label == 1)
                        for x in range(q):
                            base = n*x-w//2
                            for e in range(w):
                                diff[q*x+(base+e) % q] += label
                squared = F(sum(t*t for t in diff), (w*size)**2)
                success = F(1, 2) + F(sum(map(abs, diff)), 4*q*w*size)
                yield name, w, size, squared, success


def digit(n, j, old):
    period = 4**j
    choices = set()
    for e in (F(-1, 16), 0, F(1, 16)):
        angle = (F(n, period)+e) % 1
        d = round(4*(angle - F(old, period))) % 4
        choices.add(old + d*(period//4))
    assert choices == {n % period}
    return choices.pop()


@cache
def validate(gap):
    q = 257
    hits = 0
    for x in range(q):
        for e in range(-16, 17):
            hits += (x*gap+e+16) % q <= 32
    return F(hits, q*33)


def trial(n):
    residue = 0
    active = F(1)
    count_error = label_error = cost = F(0)
    j = 0
    while True:
        j += 1
        residue = digit(n, j, residue)
        candidate = residue or 4**j
        single = validate(n-candidate)
        stop = active * single**(j+3)
        cost += active*(j+4)
        if candidate != n:
            count_error += stop
            if prime(n) != prime(candidate):
                label_error += stop
        active -= stop
        if candidate == n:
            assert not active
            return count_error, label_error, cost


def sequential():
    for j in range(1, 5):
        group = range(4**(j-1)+1, 4**j+1)
        columns = zip(*(trial(n) for n in group))
        yield j, len(group), *(sum(col)/len(group) for col in columns)
    yield "1030_only", 1, *trial(1030)


def costs():
    for j in range(1, 9):
        max_reads = sum(k+4 for k in range(1, j+1))
        risks = [sum((F(1, q)**(k+3) for k in range(1, j)), F(0)) for q in (4, 8)]
        yield j, 4**j, max_reads, *risks


def save(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        output = csv.writer(f, lineterminator="\n")
        output.writerow(header.split())
        output.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("mixtures.csv", "inputs width per_class mean_squared_difference best_success", mixtures())
    save("sequential.csv", "group size count_error label_error mean_reads", sequential())
    save("costs.csv", "stages last_count max_reads adverse_bound independent_bound", costs())
    print("296 compared balanced classes and tested the stopping rule on 256 counts")
