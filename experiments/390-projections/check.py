"""390. Verify projection weights and all sign probabilities independently."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
ODD = (3, 5, 7, 11, 13, 17, 19)
Q = 4*prod(ODD)
SCALE = 2*prod(p-1 for p in ODD)
ROOTS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def words(menu, d):
    ps = ODD[2:]
    steps = []
    for i in range(d):
        p = ps[i % len(ps)]
        if menu == 1:
            steps.append(F(1, p))
        elif menu == 2:
            steps.append(F(1, 4*p))
        elif menu == 3:
            steps.append(F(1, p*ps[(i+1) % len(ps)]))
        else:
            steps.append(F(2**i, Q))
    return {row: sum(x*j for x, j in zip(steps, row)) % 1
            for row in product((0, 1), repeat=d)}


def projected(y, b):
    v = y*b % 1
    r = v.denominator
    if r == 1:
        return F(0)
    w = F((v.numerator*pow(b, -1, r)) % r, r)
    assert ((y-w)*b).denominator == 1
    return w


def powerset(values):
    for k in range(len(values)+1):
        yield from combinations(values, k)


def absorb(differences):
    b, steps = 60, 0
    projections = {projected(y, b) for y in differences}
    initial = len(projections)
    while True:
        primes = [p for p in ODD if any(w.denominator % p == 0 for w in projections)]
        for _, group in sorted((len(ps), prod(ps)) for ps in powerset(primes) if ps):
            if sum(group % w.denominator == 0 for w in projections)**2 >= group:
                b *= group
                steps += 1
                projections = {projected(y, b) for y in differences}
                break
        else:
            return initial, steps, b, projections


def coefficient(w):
    primes = [p for p in ODD if w.denominator % p == 0]
    assert prod(primes) == w.denominator
    return F((-1)**len(primes), prod(p-1 for p in primes))


def cancellations(projections, b):
    r = Q//b
    live = [p for p in ODD if r % p == 0]
    coords = [tuple(int(w*r) % p for p in live) for w in projections]
    count, maximum = 0, 1
    for first in coords:
        for second in coords:
            bad = {(-a*pow(c, -1, p)) % p
                   for p, a, c in zip(live, first, second) if c}
            union = sum(bool(a or c) for a, c in zip(first, second))
            j = next(m for m in range(1, union+2) if m not in bad)
            maximum = max(maximum, j)
            count += j > 1
    return count, maximum


@lru_cache(None)
def average(b, a, h):
    """Inclusion and exclusion over odd divisors, scaled by phi(Q)."""
    odds = [p for p in ODD if b % p == 0]
    mass = Q//b*2*prod(p-1 for p in odds)
    real = imag = 0
    for factors in powerset(odds):
        j = prod(factors)
        length = Q//(4*j)
        if h % length:
            continue
        signed = (-1)**len(factors)*length
        for residue, weight in ((1, 1-a), (3, 1+a)):
            phase = (h//length)*pow(j, -1, 4)*residue
            x, y = ROOTS[phase % 4]
            real += signed*weight*x
            imag += signed*weight*y
    assert real*SCALE % mass == imag*SCALE % mass == 0
    return real*SCALE//mass, imag*SCALE//mass


def index(y):
    v = y*Q
    assert v.denominator == 1
    return int(v) % Q


def kernels(b, tilt, differences, projections):
    shifts = [(index(w), coefficient(w)) for w in projections]
    result = {}
    for y in differences:
        h = index(y)
        full = average(Q, tilt, h)
        base = average(b, tilt, h)
        real = imag = 0
        for shift, weight in shifts:
            j = (h-shift) % Q
            if j % (Q//b):
                # A complete unrestricted sum in this coordinate vanishes.
                continue
            x, v = average(b, tilt, j)
            real += weight*x
            imag += weight*v
        assert (real, imag) == full
        result[h] = (*full, *base)
    return result


def answers(table, binary, d):
    rows = list(binary)
    indices = [index(binary[row]) for row in rows]
    pairs = [(j, k, table[(h-g) % Q]) for j, h in enumerate(indices)
             for k, g in enumerate(indices)]
    denominator = SCALE*(2**d)**2
    law = {}
    for signs in product((1, -1), repeat=d):
        phases = [sum(2*(s < 0)-(i % 2 == 0) for i, (s, v) in enumerate(zip(signs, row))
                      if v) for row in rows]
        full = restricted = full_i = restricted_i = 0
        for j, k, (x, y, u, v) in pairs:
            a, c = ROOTS[(phases[j]-phases[k]) % 4]
            full += x*a-y*c
            full_i += x*c+y*a
            restricted += u*a-v*c
            restricted_i += u*c+v*a
        assert not full_i and not restricted_i
        law[signs] = F(full, denominator), F(restricted, denominator)
    return law


def signals(menu, d, tilt, law, bound):
    gap = [a-c for a, c in law.values()]
    positive = sum(g for g in gap if g > 0)
    largest = max(map(abs, gap))
    relative = max(abs(1-a/c) for a, c in law.values() if c)
    return (menu, d, tilt, sum(bool(g) for g in gap), largest, relative,
            positive, bound*2**(d-1), F(bound, 2))


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        data = list(csv.reader(stream))
    assert len(data) == count+1 and data[0] == columns.split()
    return iter(data[1:])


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

    def compare(iterator, case, row):
        test(case, "all fields", list(map(str, row)) == next(iterator))
        if details:
            print(*row)

    weight_file = read("weights.csv", "menu d full initial steps B final R cancellations multiplier", 24)
    law_file = read("signals.csv", "menu d tilt changed absolute relative tv coarse weighted", 48)
    last, variation, largest = {}, {}, []
    for menu in range(1, 5):
        previous = {}
        for d in range(1, 7):
            case = menu, d
            binary = words(menu, d)
            ds = {(x-y) % 1 for x in binary.values() for y in binary.values()}
            initial, steps, b, vs = absorb(ds)
            bound = sum(abs(coefficient(w)) for w in vs if w)
            count, maximum = cancellations(vs, b)
            compare(weight_file, case, (*case, len(ds), initial, steps, b,
                                        len(vs), bound, count, maximum))
            test(case, "projections", 0 in vs and 1 <= len(vs) <= initial <= len(ds) <= 3**d)
            test(case, "absorption", b % 60 == Q % b == 0
                 and 0 <= steps <= sum(b % p == 0 for p in ODD[2:])
                 and bool(steps) == (b != 60))
            test(case, "weight", bound >= 0 and (bound == 0) == (len(vs) == 1))
            if d == 6:
                largest.append(maximum)
                if menu == 1:
                    first = b, vs
                    test(case, "B=420", b == 420, True)
                if menu == 2:
                    test(case, "times four", first == (b, {4*w % 1 for w in vs}))
                if menu == 4:
                    test(case, "no absorption", not steps, True)

            for tilt in (0, 1):
                key = menu, d, tilt
                kernel = kernels(b, tilt, ds, vs)
                law = answers(kernel, binary, d)
                row = signals(menu, d, tilt, law, bound)
                compare(law_file, key, row)
                test(key, "ranges", all(0 <= x <= 1 for pair in law.values() for x in pair))
                test(key, "normalization", all(sum(probs) == 1 for probs in zip(*law.values())))
                test(key, "leaf bound", all(abs(a-c) <= bound*c for a, c in law.values()))
                tv, coarse, weighted = row[-3:]
                test(key, "total variation", 0 <= tv <= weighted <= coarse)
                if d > 1:
                    test(key, "marginal", all(law[h+(1,)][0]+law[h+(-1,)][0] == pair[0]
                                             for h, pair in previous[tilt].items()))
                previous[tilt] = law
                if d == 6:
                    last[menu, tilt] = law
                    variation[menu, tilt] = tv
                    if menu == 1:
                        test(key, "coarse", coarse > 1, True)
                        test(key, "weighted", weighted < 1, True)
                        test(key, "strict", 0 < tv < weighted, True)
                    if menu == 4:
                        test(key, "below first", tv < variation[1, tilt], True)
        for i in range(2):
            changes = any(pair[i] != last[menu, 1][h][i] for h, pair in last[menu, 0].items())
            test((menu, i), "tilt effect", changes == (menu in (2, 4)), True)
    test(6, "multiplier above two", max(largest) > 2, True)
    print("390 checked 24 projection sets and 48 pairs of probability laws.")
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
