"""387. Compare unit averages and binary decisions at known positions."""
import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil, floor, isqrt, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 1 << 60
PRIMES = (11, 13, 17, 19, 23)
POWERS = (121, *PRIMES[1:])
B = prod(POWERS)


def positions(menu, d):
    for i in range(d):
        a, b = POWERS[i % 5], POWERS[(i+1) % 5]
        yield (B//121, (1 << i)*(B//121), B//a, B//(a*b), 1 << i)[menu-1]


def supports(menu, d):
    steps = tuple(positions(menu, d))

    def words(digits):
        return {sum(i*j for i, j in zip(steps, row)) % B
                for row in product(digits, repeat=d)}

    ternary = words((-1, 0, 1))
    binary = words((0, 1))
    order = sorted(range(1, 32), key=lambda m: (m.bit_count(), m))
    moduli = [prod(q for i, q in enumerate(POWERS) if m >> i & 1)
              for m in range(32)]
    mask, rounds = 31, 0
    while True:
        modulus = moduli[mask]
        differences = {a % modulus for a in ternary}
        for group in order:
            if group & mask != group:
                continue
            outside = modulus//moduli[group]
            if sum(a % outside == 0 for a in differences) >= 4**group.bit_count():
                mask ^= group
                rounds += 1
                break
        else:
            break
    remaining = {a % modulus for a in binary}

    def entry(h):
        value = F(1)
        for i, (q, p) in enumerate(zip(POWERS, PRIMES)):
            if mask >> i & 1 and h % q:
                if h % (q//p):
                    return F(0)
                value /= p-1
        return value

    means = {h: entry(h) for h in differences if h}
    zero = 0
    largest = F(0)
    for a in remaining:
        row = [means[(a-c) % modulus] for c in remaining if c != a]
        zero += row.count(0)
        largest = max(largest, sum(row))
    return (menu, d, len(ternary), rounds, mask ^ 31, len(differences),
            len(remaining), zero, largest, sum(means.values()))


@lru_cache(None)
def pi_bounds(k):
    def atan(m):
        s = sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(k))
        return s, s+F(1, (2*k+1)*m**(2*k+1))

    a, b = atan(5)
    c, d = atan(239)
    unit = 1 << (4*k)
    return F(floor(unit*(16*a-4*d)), unit), F(ceil(unit*(16*b-4*c)), unit)


def cosine(x, k):
    term = total = F(1)
    for j in range(1, k+1):
        term = -term*x*x/((2*j-1)*(2*j))
        total += term
    return total-term*x*x/((2*k+1)*(2*k+2)), total


@lru_cache(None)
def plus(turn):
    turn = min(turn, 1-turn)
    if turn == 0:
        return SCALE
    if turn == F(1, 4):
        return SCALE//2
    reflect = turn > F(1, 4)
    if reflect:
        turn = F(1, 2)-turn
    k = 20
    while True:
        a, b = pi_bounds(k)
        lo = cosine(2*b*turn, k)[0]
        hi = cosine(2*a*turn, k)[1]
        if reflect:
            lo, hi = -hi, -lo
        low, high = (floor((1+x)*(SCALE//2)) for x in (lo, hi))
        if low == high:
            assert 0 <= low <= SCALE
            return low
        k *= 2


def classroom(n):
    z = isqrt(10*(n.bit_length()-1))
    top = 2*n
    prime, clear = (bytearray([1])*top for _ in range(2))
    for p in range(2, isqrt(top-1)+1):
        if prime[p]:
            for j in range(p*p, top, p):
                prime[j] = 0
            if p <= z:
                for j in range(p, top, p):
                    clear[j] = 0
    menu = [j for j in range(z+1, n) if prime[j]][:3]
    assert len(menu) == 3
    b = prod(menu)
    primes = Counter(j % b for j in range(n, top) if prime[j])
    composites = Counter(j % b for j in range(n, top) if clear[j] and not prime[j])
    p, c = sum(primes.values()), sum(composites.values())
    signed = {a: c*primes[a]-p*composites[a] for a in primes.keys() | composites.keys()}
    return z, menu, p, c, signed


def scores(n):
    z, menu, p, c, signed = classroom(n)
    full = F(1, 2)+F(sum(map(abs, signed.values())), 4*p*c)
    readings = []
    for q, a, t in product(menu, (1, 2), (F(0), F(1, 4))):
        table = [plus((F(j*a, q)-t) % 1) for j in range(q)]
        values = [table[j % q] for j in signed]
        readings.extend((values, [SCALE-x for x in values]))
    actions = range(12)

    @lru_cache(None)
    def difference(history):
        weights = list(signed.values())
        for y in history:
            weights = [w*v for w, v in zip(weights, readings[y])]
        return abs(sum(weights))

    def fixed(seq):
        return sum(difference(tuple(sorted(2*a+b for a, b in zip(seq, bits))))
                   for bits in product((0, 1), repeat=len(seq)))

    @lru_cache(None)
    def adaptive(history, left):
        if not left:
            return difference(history)
        return max(sum(adaptive(tuple(sorted((*history, 2*a+b))), left-1)
                       for b in (0, 1)) for a in actions)

    for d in (1, 2, 3):
        repeat = max(fixed((a,)*d) for a in actions)
        chosen = max(map(fixed, combinations_with_replacement(actions, d)))
        raw = repeat, chosen, adaptive((), d)
        results = [F(1, 2)+F(v, 4*p*c*SCALE**d) for v in raw]
        yield n, z, p, c, d, *results, F(d, SCALE), full
    adaptive.cache_clear()
    difference.cache_clear()


def save(name, columns, data, count):
    rows = list(data)
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("support.csv", "menu d initial steps deleted differences binary zeros maximum bound",
         (supports(m, d) for m in range(1, 6) for d in range(1, 9)), 40)
    save("scores.csv", "N z primes composites d repeated fixed adaptive error full",
         (row for n in (128, 256, 1024, 8192) for row in scores(n)), 12)
