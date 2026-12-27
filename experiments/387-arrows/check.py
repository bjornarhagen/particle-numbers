"""Independent checks by paired words, inclusion and exclusion, and error masses."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial, isqrt, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 2**60


def subsets(items):
    for k in range(1, len(items)+1):
        yield from combinations(items, k)


def support(menu, d):
    primes = (11, 13, 17, 19, 23)
    powers = {p: p*p if p == 11 else p for p in primes}
    mask = {p: 2**i for i, p in enumerate(primes)}
    b = prod(powers.values())
    chain = list(powers.values())*2
    words = {0}
    for i in range(d):
        if menu == 1:
            x = F(1, 121)
        elif menu == 2:
            x = F(2**i, 121)
        elif menu == 3:
            x = F(1, chain[i])
        elif menu == 4:
            x = F(1, chain[i]*chain[i+1])
        else:
            x = F(2**i, b)
        v = x*b
        assert v.denominator == 1
        words |= {(u+int(v)) % b for u in words}

    diffs = {(a-c) % b for a in words for c in words}
    live, deleted, steps = list(primes), 0, 0
    while True:
        coords = {tuple(h % powers[p] for p in live) for h in diffs}
        active = [sum(mask[p] for p, u in zip(live, row) if u) for row in coords]
        choices = []
        for subset in subsets(live):
            bitset = sum(mask[p] for p in subset)
            if sum(not (h & ~bitset) for h in active) >= 4**len(subset):
                choices.append((len(subset), bitset, subset))
        if not choices:
            break
        _, bits, group = min(choices)
        live = [p for p in live if p not in group]
        steps += 1
        deleted += bits

    m = prod(powers[p] for p in live)
    divisors = [(1, m)]+[((-1)**len(ps), m//prod(ps)) for ps in subsets(live)]
    units = sum(sign*length for sign, length in divisors)
    binary = {v % m for v in words}
    table = {}
    for h in {v % m for v in diffs}:
        table[h] = abs(sum(sign*length for sign, length in divisors if not h % length))
    assert table.pop(0) == units > 0
    sums = dict.fromkeys(binary, 0)
    zeros = 0
    for a, c in combinations(binary, 2):
        value = table[(a-c) % m]
        sums[a] += value
        sums[c] += value
        if value == 0:
            zeros += 2
    return (menu, d, len(diffs), steps, deleted, len(table)+1, len(sums), zeros,
            F(max(sums.values()), units), F(sum(table.values()), units))


@lru_cache(None)
def pi_interval(k):
    def bounds(q):
        total = F(0)
        power = q
        for i in range(k):
            total += F(1, (2*i+1)*power)
            power *= -q*q
        before = total-F(1, (2*k-1)*(power//(-q*q)))
        return total, before

    a, c = bounds(5)
    b, d = bounds(239)
    den = 10**k
    return F((16*a-4*d)*den//1, den), F(-((4*b-16*c)*den//1), den)


def sine(turn):
    sign = 1
    if turn > F(1, 2):
        sign = -1
        turn -= F(1, 2)
    turn = min(turn, F(1, 2)-turn)
    if not turn:
        return UNIT//2
    if turn == F(1, 4):
        return UNIT if sign > 0 else 0
    k = 24
    while True:
        left, right = pi_interval(k)
        a, b = 2*left*turn, 2*right*turn
        assert 0 < a < b < left/2
        lo = hi = F(0)
        for j in range(k):
            r = 2*j+1
            lo += F((-1)**j, factorial(r))*a**r
            if j < k-1:
                hi += F((-1)**j, factorial(r))*b**r
        if sign < 0:
            lo, hi = -hi, -lo
        lower = (1+lo)*UNIT//2
        upper = (1+hi)*UNIT//2
        if lower == upper:
            assert 0 <= lower <= UNIT
            return lower
        k *= 2


def is_prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def scores(start):
    z = isqrt(10*{128: 7, 256: 8, 1024: 10, 8192: 13}[start])
    primes, composites = [], []
    for n in range(start, 2*start):
        if is_prime(n):
            primes.append(n)
        elif all(n % i for i in range(2, z+1)):
            composites.append(n)
    p, c = len(primes), len(composites)
    qs = [i for i in range(z+1, 48) if is_prime(i)][:3]
    assert len(qs) == 3
    b = prod(qs)
    groups = [[0, 0] for _ in range(b)]
    for n in primes:
        groups[n % b][0] += c
    for n in composites:
        groups[n % b][1] += p
    full = 1-F(sum(map(min, groups)), 2*p*c)

    kernels = {}
    for q, a, offset in product(qs, [1, 2], [0, 1]):
        key = (q, a, offset)
        values = [sine((F(a*i, q)+F(offset, 4)) % 1) for i in range(q)]
        kernels[key, 1] = [values[i % q] for i in primes+composites]
        kernels[key, 0] = [UNIT-x for x in kernels[key, 1]]
    actions = [k for k, sign in kernels if sign]
    assert len(actions) == 12

    @lru_cache(None)
    def costs(history):
        masses = [prod(v) for v in zip(*(kernels[h] for h in history))]
        return min(c*sum(masses[:p]), p*sum(masses[p:]))

    def schedule(sequence):
        return sum(costs(tuple(sorted(zip(sequence, bits))))
                   for bits in product([0, 1], repeat=len(sequence)))

    def tree(history, d):
        if len(history) == d:
            return costs(tuple(sorted(history)))
        return min(tree(history+[(k, 1)], d)+tree(history+[(k, 0)], d)
                   for k in actions)

    for d in range(1, 4):
        repeat = min(schedule([a]*d) for a in actions)
        standard = min(schedule(seq) for seq in product(actions, repeat=d))
        losses = repeat, standard, tree([], d)
        results = [1-F(x, 2*p*c*UNIT**d) for x in losses]
        yield start, z, p, c, d, *results, F(d, UNIT), full
    costs.cache_clear()


def rows(file, columns, count):
    with (BASE/file).open(newline="") as stream:
        data = list(csv.reader(stream))
    assert data[0] == columns.split() and len(data) == count+1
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

    def compare(table, case, row):
        test(case, "all fields", next(table) == list(map(str, row)))
        if details:
            print(*row)

    def greater(case, name, value, error):
        if value-error > 0:
            test(case, name, True)
        elif value+error <= 0:
            test(case, name, False, True)
        else:
            unresolved.append((case, name))

    table = rows("support.csv", "menu d initial steps deleted differences binary zeros maximum bound", 40)
    for menu in range(1, 6):
        for d in range(1, 9):
            row = support(menu, d)
            case = menu, d
            compare(table, case, row)
            _, _, count, steps, mask, diff, size, zeros, maximum, bound = row
            test(case, "steps", 0 <= mask < 32 and 0 <= steps <= mask.bit_count()
                 and bool(steps) == bool(mask))
            test(case, "counts", 1 <= size <= diff <= count <= 3**d
                 and size <= 2**d and 0 <= zeros <= size*(size-1))
            test(case, "bound", 0 <= maximum <= bound)
            test(case, "below one", maximum < 1, True)
            if case == (1, 1):
                test(case, "higher power", not steps and zeros > 0)
            if case == (2, 2):
                test(case, "delete 11", mask == 1)
            if case == (4, 8):
                test(case, "some deletion", steps > 0, True)
            if menu == 5:
                test(case, "none deleted", steps == 0, True)

    table = rows("scores.csv", "N z primes composites d repeated fixed adaptive error full", 12)
    fixed_gains, adaptive_gains = [], []
    for n in (128, 256, 1024, 8192):
        for row in scores(n):
            _, _, p, c, d, repeated, fixed, adaptive, error, full = row
            case = n, d
            compare(table, case, row)
            test(case, "lists and order", p > 0 and c > 0 and
                 F(1, 2) <= repeated <= fixed <= adaptive <= full <= 1)
            if d == 1:
                test(case, "one sign", repeated == fixed == adaptive)
                first = repeated
            else:
                test(case, "depth order", all(a >= b for a, b in zip(row[5:8], previous)))
            previous = row[5:8]
        greater(n, "three vs one", adaptive-first-F(1, 100), error+F(1, UNIT))
        greater(n, "whole mark", full-adaptive, error)
        fixed_gains.append(fixed-repeated)
        adaptive_gains.append(adaptive-fixed)
        if n == 128:
            greater(n, "above 60%", adaptive-F(3, 5), error)
        if n == 8192:
            greater(n, "below 60%", F(3, 5)-adaptive, error)

    greater(3, "fixed gain", max(fixed_gains)-F(1, 1000), F(6, UNIT))
    greater(3, "feedback gain", max(adaptive_gains)-F(1, 1000), F(6, UNIT))
    print("387 checked 40 frequency comparisons and 12 sign menus.")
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
