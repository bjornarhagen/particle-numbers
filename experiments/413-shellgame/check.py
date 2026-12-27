"""413. Check three-square labels and optimize on exact signed likelihood histograms."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb
from pathlib import Path


def read(name, fields, length):
    with Path(__file__).with_name(name+".csv").open(encoding="ascii", newline="") as f:
        header, *rows = csv.reader(f)
    assert header == fields and len(rows) == length
    return iter(rows)


def enumerate_squares():
    filled = bytearray(2**18+1)
    squares = [k*k for k in range(513)]
    for i, a in enumerate(squares):
        for j in range(i, 513):
            if a+2*squares[j] >= len(filled):
                break
            start = a+squares[j]
            for c in squares[j:]:
                if start+c >= len(filled):
                    break
                filled[start+c] = 1
    expected = bytearray([1])*len(filled)
    for j in range(9):
        for n in range(7 << (2*j), len(filled), 8 << (2*j)):
            assert expected[n]
            expected[n] = 0
    assert expected == filled
    return filled


def tree(group, depth, lengths):
    if all(group):
        return 0, 0, 0
    if not any(group):
        lengths[depth] += len(group)
        return 0, 0, 0
    x, y, z = tree(group[::2], depth+1, lengths)
    u, v, w = tree(group[1::2], depth+1, lengths)
    return x+u+1, max(y, v)+1, z+w+len(group)


def shift_tests(filled):
    for q, limit in ((4, 2), (16, 6)):
        allowed = [all(filled[d+q*j] for j in range(8)) for d in range(q)]
        best = 0
        for mask in range(1 << q):
            chosen = [j for j in range(q) if mask >> j & 1]
            if all(allowed[(x-y) % q] for x in chosen for y in chosen if x != y):
                best = max(best, len(chosen))
        assert best == limit
    for k in (1, 2, 3):
        base = 16**k
        offsets = [j for j in range(base)
                   if all((j >> (4*h)) % 16 in (0, 3, 6, 8, 11, 14) for h in range(k))]
        assert len(offsets) == 6**k
        for i in offsets:
            for j in offsets:
                assert filled[7*base+i-j] == (i != j)


def costs(filled, details):
    rows = read("costs", ["m", "empty", "fixed", "adaptive", "average", "shifts"], 16)
    shift_tests(filled)
    for m in range(3, 19):
        n = 2**m
        k = (m-1)//2
        lengths = Counter()
        fixed, adaptive, total = tree(filled[1:n+1], 0, lengths)
        assert fixed == 4*k-1 and adaptive == 2*k+1
        assert total == n*(3-F(5, 4**k))
        for d in range(m+1):
            failures = sum(size for j, size in lengths.items() if j > d)
            a = sum(2*j+3 <= d for j in range(k))
            assert failures*6*4**(a+k) == n*(4**k-4**a)
        maximum = 6**(m//2)*(2 if m & 1 else 1)
        row = (m, sum(lengths.values()), fixed, adaptive, F(total, n), maximum)
        assert next(rows) == list(map(str, row))
        if details:
            print("413 costs", *row)


Z = (0,)*8


def combine(x, y, scale=1):
    return tuple(a+scale*b for a, b in zip(x, y, strict=True))


def multiply(x, y):
    # Basis 1,h_j,h_{2j},... with j=8/n.
    n = len(x)
    out = [0]*n

    def add(r, v):
        if r == 0:
            out[0] += 2*v
        elif r < n:
            out[r] += v
        elif r > n:
            out[2*n-r] -= v

    for i, a in enumerate(x):
        for j, b in enumerate(y):
            if a*b:
                if not i or not j:
                    out[i+j] += a*b
                else:
                    add(i+j, a*b)
                    add(abs(i-j), a*b)
    return tuple(out)


@lru_cache(32768)
def sign(values):
    n = len(values)
    if n == 1:
        return (values[0] > 0)-(values[0] < 0)
    x, y = values[::2], list(values[1::2])
    for i in range(len(y)-1, 0, -1):
        y[i-1] -= y[i]
    y = tuple(y)
    a, b = sign(x), sign(y)
    if not a or not b or a == b:
        return a or b
    factor = (2,) if n == 2 else (2, 1)+(0,)*(n//2-2)
    delta = combine(multiply(x, x), multiply(factor, multiply(y, y)), -1)
    result = a*sign(delta)
    assert result
    return result


def best(left, right):
    if left is None:
        return right
    if right is None:
        return left
    return right if sign(combine(left, right, -1)) > 0 else left


def settings(filled):
    empty = {n for n in range(1, 33) if not filled[n]}
    assert empty == {7, 15, 23, 28, 31}
    menu = sorted({(x, n*x % 16) for x in (16, 8, 4, 12, 2, 1, 3) for n in empty})
    assert len(menu) == 15
    allowed = []
    for phase in (16, 0):
        for x, t in menu:
            allowed.append(frozenset(n for n in range(1, 33) if (n*x-t) % 32 != phase))
    return menu, allowed, empty


def moments(filled):
    vectors = {}
    for x, t in product(range(32), repeat=2):
        # First eight entries for empty, last eight for filled.
        # Only the final sums are real. We can discard the upper half
        # of the reduced powers because lower coefficients add linearly.
        v = [0]*16
        for n in range(1, 33):
            j = (n*x-t) % 32
            if j % 16 < 8:
                v[8*filled[n]+j % 16] += 1 if j < 16 else -1
        vectors[x, t] = tuple(v)
    return vectors


def likelihood(hist, menu, vectors, b):
    terms = [(0, 0, 1)]
    for index in hist:
        x, t = menu[index % 15]
        s = 1 if index < 15 else -1
        more = []
        for a, c, w in terms:
            more.append((a, c, b*w))
            more.append((a+x, c+t, s*w))
            more.append((a-x, c-t, s*w))
        terms = more
    result = [0]*16
    for a, c, w in terms:
        for i, v in enumerate(vectors[a % 32, c % 32]):
            if v:
                result[i] += w*v
    return tuple(result[:8]), tuple(result[8:])


def advance(hist, i):
    return tuple(sorted(hist+(i,)))


def certainty(hist, sums, next_costs, allowed, empty):
    if Z in sums:
        return Z
    charge = tuple(v*4**(4-len(hist)) for v in combine(*sums))
    if len(hist) == 4:
        survivors = frozenset.intersection(*(allowed[i] for i in hist))
        assert survivors & empty and survivors-empty
        for i in range(15):
            l = survivors.intersection(allowed[i])
            r = survivors.intersection(allowed[i+15])
            if (not l & empty or not l-empty) and (not r & empty or not r-empty):
                return charge
        return None
    opt = None
    for i in range(15):
        left = next_costs[advance(hist, i)]
        right = next_costs[advance(hist, i+15)]
        if None not in (left, right):
            opt = best(opt, combine(left, right))
    return None if opt is None else combine(charge, opt)


def fixed_error(stop, d):
    # Accumulate the grouped answer probabilities for each unsigned list.
    totals = {}
    for hist, loss in stop.items():
        settings = tuple(sorted(s % 15 for s in hist))
        count = Counter(hist)
        weight = 1
        for i in set(settings):
            weight *= comb(count[i]+count[i+15], count[i])
        totals[settings] = combine(totals.get(settings, Z), loss, weight)
    assert len(totals) == comb(14+d, d)
    pick = None
    for value in totals.values():
        pick = best(pick, value)
    return pick


def optimize(filled, b):
    menu, allowed, empty = settings(filled)
    vectors = moments(filled)
    prior = {}
    times = {}
    fixed = {}
    size = 0
    for d in reversed(range(5)):
        answers = {k: {} for k in range(d, 5)}
        costs = {}
        for hist in combinations_with_replacement(range(30), d):
            size += 1
            pair = likelihood(hist, menu, vectors, b)
            answers[d][hist] = best(*pair)
            if b == 2:
                costs[hist] = certainty(hist, pair, times, allowed, empty)
            for cap, values in prior.items():
                pick = None
                for i in range(15):
                    value = combine(values[advance(hist, i)], values[advance(hist, i+15)])
                    pick = best(pick, value)
                answers[cap][hist] = pick
        fixed[d] = fixed_error(answers[d], d)
        prior, times = answers, costs
    assert size == 46376
    return fixed, [prior[d][()] for d in range(5)], times.get(())


def errors(filled, tests, details):
    fields = ["v", "d", "bit_error"]
    for name in ["fixed", "adaptive", "mean"]:
        fields += [name+str(k) for k in range(8)]
    saved = read("errors", fields, 10)
    for b in [2, 4]:
        fixed, adaptive, time = optimize(filled, b)
        if b == 2:
            mean = tuple(F(x, 32*256) for x in time)
            cap = (F(43, 16), *Z[1:])
            assert best(cap, mean) == mean
            tests["mean"] = mean == cap
        last = (F(5, 32), *Z[1:])
        fast = last
        for d in range(5):
            ref = F(5 if d <= 2 else 1, 32)
            old = (ref, *Z[1:])
            a, c = [tuple(F(x, 32*(2*b)**d) for x in values[d]) for values in (fixed, adaptive)]
            assert best(last, a) == a and best(fast, c) == c
            assert best(a, c) == c and sign(c) >= 0
            if b == 2:
                assert best(old, c) == c
                if d == 2:
                    tests["two"] = sign(combine(a, old, -1)) < 0
                if d >= 3:
                    tests["adaptive", d] = c == old
            else:
                compare = (F(5, 32), *Z[1:])
                tests["half", d] = (compare == c if d < 4 else a != compare)
            row = [F(2, b), d, ref, *a, *c, *mean]
            assert next(saved) == list(map(str, row))
            if details:
                print("413 menu", *row)
            last, fast = a, c


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    tests = {}
    occupied = enumerate_squares()
    costs(occupied, details)
    errors(occupied, tests, details)
    print("413 verified 16 range costs and 10 optimized menu rows")
    print("Forecast misses", [k for k, ok in tests.items() if not ok])
