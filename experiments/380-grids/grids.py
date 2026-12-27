"""380. Score noisy grid averages and optimize five weights by determinants."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
DENOMS = (3, 4, 5, 6, 8)


def counts(start):
    end = 2*start
    z = isqrt(10*(start.bit_length()-1))
    prime = bytearray([1])*end
    passed = bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for k in range(p*p, end, p):
                prime[k] = 0
            if p <= z:
                for k in range(p, end, p):
                    passed[k] = 0
    grids = [p for p in range(z+1, start) if prime[p]][:8]
    assert len(grids) == 8
    hits = bytearray(end)
    for i, q in enumerate(grids):
        for k in range(q, end, q):
            hits[k] |= 1 << i
    bins = [[0, 0] for _ in range(grids[0])]
    hist = Counter()
    for n in range(start, end):
        if passed[n]:
            bins[n % grids[0]][prime[n]] += 1
            if prime[n]:
                assert hits[n] == 0
            else:
                hist[hits[n]] += 1
    p = sum(row[1] for row in bins)
    c = sum(hist.values())
    plain = F(sum(max(p*v, c*u) for v, u in bins), 2*p*c)
    return (start, z, p, c), grids, hist, plain


def positions(grids, mask):
    return 1+sum(q-1 for i, q in enumerate(grids) if mask >> i & 1)


def batches(sizes, grids, hist, plain):
    c = sizes[3]
    none = hist[0]
    single = sum(num for key, num in hist.items() if key.bit_count() == 1)
    many = c-none-single

    def four(mask):
        hits = sum(num for pattern, num in hist.items() if pattern & mask)
        return F(c+hits, 2*c)

    best, mask = min(((four(i), i) for i in range(256) if i.bit_count() == 4),
                     key=lambda pair: (-pair[0], pair[1]))
    first = positions(grids, 15)
    all_sites = positions(grids, 255)
    together = 1-F(2*none+single, 4*c)
    repeated = 1-F(4*none+single, 8*c)
    split = 1-F(none, 2*c)
    return (*sizes, *grids, none, single, many, plain, mask, four(15), first, best,
            positions(grids, mask), together, all_sites, repeated, 2*all_sites,
            split, first+positions(grids, 240))


def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def solve(active):
    # Rows are four coefficients followed by the constant and slope of
    # the right side as a function of 2 eta. Use Cramer's rule for both.
    rows = [row[:4] for row in active]
    cofactors = []
    for i in range(4):
        short = rows[:i]+rows[i+1:]
        cofactors.append([(-1)**(i+j)*det3(*(row[:j]+row[j+1:] for row in short))
                          for j in range(4)])
    det = sum(a*b for a, b in zip(rows[0], cofactors[0]))
    if not det:
        return
    base = [sum(row[4]*v for row, v in zip(active, col)) for col in zip(*cofactors)]
    slope = [sum(row[5]*v for row, v in zip(active, col)) for col in zip(*cofactors)]
    for k in DENOMS:
        numerators = [k*u+2*v for u, v in zip(base, slope)]
        numerators.append(det*k-sum(numerators))
        if all(num*det >= 0 for num in numerators):
            yield k, tuple(F(num, k*det) for num in numerators)


def vertices():
    # Substitute w4 = 1 - w0 - w1 - w2 - w3.
    constraints = []
    for mask in range(1, 31):
        last = mask >> 4
        left = tuple(((mask >> i) & 1)-last for i in range(4))
        constraints.append((*left, -last, 1))
        if mask.bit_count() == 1:
            constraints.append((*left, -last, 0))
    result = {k: set() for k in DENOMS}
    for active in combinations(constraints, 4):
        for k, weights in solve(active):
            result[k].add(weights)
    return result


def response(weights, k):
    denom = lcm(*(x.denominator for x in weights))
    sums = [0]
    for value in weights:
        tick = int(value*denom)
        sums += [x+tick for x in sums]
    return [min(2*denom, k*x) for x in sums], 2*denom


def score(hist, c, readings):
    gains, scale = readings
    return F(1, 2)+F(sum(gains[i]*count for i, count in hist.items()), 2*c*scale)


def optimized(sizes, grids, hist, choices):
    start, _, _, c = sizes
    small = Counter()
    for pattern, num in hist.items():
        small[pattern & 31] += num
    for k in DENOMS:
        candidates = []
        for mask in range(1, 32):
            weights = [F(mask >> i & 1, mask.bit_count()) for i in range(5)]
            candidates.append((-score(small, c, response(weights, k)), mask))
        minus_equal, best = min(candidates)
        minus_free, chosen = min((-score(small, c, reply), point)
                                 for point, reply in choices[k])
        used = sum(1 << i for i, val in enumerate(chosen) if val)
        yield (start, F(1, k), best, -minus_equal, positions(grids, best),
               *chosen, -minus_free, positions(grids, used))


def save(name, header, rows, count):
    assert len(rows) == count
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    choices = {k: [(point, response(point, k)) for point in points]
               for k, points in vertices().items()}
    first, second = [], []
    for start in (128, 256, 1024, 8192, 65536):
        sizes, grids, hist, plain = counts(start)
        first.append(batches(sizes, grids, hist, plain))
        second.extend(optimized(sizes, grids, hist, choices))
    save("batches.csv", "N z primes composites q0 q1 q2 q3 q4 q5 q6 q7 none one multiple "
         "plain mask first first_cost best best_cost together together_cost "
         "repeat repeat_cost split split_cost", first, 5)
    save("weights.csv", "N eta mask equal equal_cost w0 w1 w2 w3 w4 optimum cost",
         second, 25)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
