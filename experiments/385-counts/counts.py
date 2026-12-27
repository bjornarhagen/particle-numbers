"""385. Compare photon allocations using exact integer binomial likelihoods."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil, comb, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12
STEPS = 8192


def limits():
    half = F(1, 2)
    menus = ((1, 0, None, None), (1, half, None, None), (1, 1, None, None),
             (2, 0, None, None), (2, 1, None, None), (2, 2, None, None),
             (2, 2, 0, F(3, 2)))
    for i, (tau, gamma, grids, sites) in enumerate(menus, 1):
        hardware = []
        if grids is not None:
            hardware.append(grids+gamma)
        if sites is not None:
            hardware.extend((sites, (sites+gamma)/2))
        bright = F(tau+gamma)/2
        for k in (0, 1, 2, 4, 8, 16):
            d = F(k, 16)
            low = high = 0
            for j in range(STEPS+1):
                loss = d*F(STEPS+j, STEPS)**2
                h = min(bright-loss, tau-2*loss, *hardware)
                score = half if h <= half else 1-F(1, 4)/h
                if not j:
                    start = h
                else:
                    low += floor(score*UNIT)
                if j < STEPS:
                    high += ceil(score*UNIT)
            yield i, d, start, h, low, high


def classroom(start):
    z = isqrt(10*(start.bit_length()-1))
    end = 2*start
    prime = bytearray([1])*end
    allowed = bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for j in range(p*p, end, p):
                prime[j] = 0
            if p <= z:
                for j in range(p, end, p):
                    allowed[j] = 0
    grids = [p for p in range(z+1, start) if prime[p]][:8]
    assert len(grids) == 8
    marks = bytearray(end)
    for i, q in enumerate(grids):
        for j in range(q, end, q):
            marks[j] |= 1 << i
    hist = Counter()
    p = 0
    for n in range(start, end):
        if not allowed[n]:
            continue
        if prime[n]:
            p += 1
            assert not marks[n]
        else:
            hist[marks[n]] += 1
    c = sum(hist.values())
    assert min(p, c) > 0
    return (start, z, p, c), grids, hist


def sites(mask, grids):
    return 1+sum(q-1 for j, q in enumerate(grids) if mask >> j & 1)


def binomial(mask, pattern, t, base):
    k = mask.bit_count()
    j = (mask & pattern).bit_count()
    assert not base % (4*k)
    plus = (2*k+j)*(base//(4*k))
    return tuple(comb(t, i)*plus**i*(base-plus)**(t-i) for i in range(t+1))


def kernel(mask, labels, t, base):
    return tuple(zip(*(binomial(mask, pattern, t, base) for pattern in labels)))


def update(weights, factors):
    return tuple(x*y for x, y in zip(weights, factors))


def fixed(weights, reports, depth=0):
    if depth == len(reports):
        return max(weights[0], sum(weights[1:]))
    return sum(fixed(update(weights, row), reports, depth+1) for row in reports[depth])


def repeated(patterns, t, d):
    for pattern in patterns:
        law = binomial(255, pattern, t, 32)
        total = [1]
        for _ in range(d):
            following = [0]*(len(total)+t)
            for i, u in enumerate(total):
                for j, v in enumerate(law):
                    following[i+j] += u*v
            total = following
        assert tuple(total) == binomial(255, pattern, t*d, 32)


def broad(counts, grids, hist):
    patterns = (0, *hist)
    initial = (counts[3], *hist.values())
    for photons in (8, 16):
        for d in (1, 2, 4, 8):
            size = 8//d
            masks = [((1 << size)-1) << (j*size) for j in range(d)]
            reports = [kernel(mask, patterns, photons//d, 32) for mask in masks]
            score = F(fixed(initial, reports), sum(initial)*32**photons)
            repeated(patterns, photons//d, d)
            cost = sum(sites(mask, grids) for mask in masks)
            yield (*counts, photons, d, 0, masks[0], score, cost)


def adaptive(weights, remaining, t, options):
    # Keep all masses and site charges in units of the final denominator.
    if not remaining:
        return max(weights[0], sum(weights[1:])), 0, 0
    mass = sum(weights)*48**(remaining*t)
    best = None
    for mask, (report, cost) in options.items():
        correct = 0
        charge = mass*cost
        for factors in report:
            gain, extra, _ = adaptive(update(weights, factors), remaining-1, t, options)
            correct += gain
            charge += extra
        candidate = -correct, charge, mask
        if best is None or candidate < best:
            best = candidate
    return -best[0], best[1], best[2]


def optimized(counts, grids, hist):
    small = Counter()
    for pattern, count in hist.items():
        small[pattern & 15] += count
    patterns = (0, *small)
    initial = (counts[3], *small.values())
    den = sum(initial)*48**4
    for d in (1, 2, 4):
        t = 4//d
        masks = (1, 2, 4, 8) if d == 4 else range(1, 16)
        actions = {m: (kernel(m, patterns, t, 48), sites(m, grids)) for m in masks}
        choices = []
        for seq in combinations_with_replacement(masks, d):
            reports = [actions[m][0] for m in seq]
            cost = sum(actions[m][1] for m in seq)
            choices.append((-fixed(initial, reports), cost, seq))
        minus_best, cost, seq = min(choices)
        yield (*counts, 4, d, 1, seq[0], F(-minus_best, den), cost)
        gain, charge, first = adaptive(initial, d, t, actions)
        yield (*counts, 4, d, 2, first, F(gain, den), F(charge, den))


def batches():
    for start in (128, 256, 1024, 8192, 65536):
        data = classroom(start)
        yield from broad(*data)
        yield from optimized(*data)


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("limits.csv", "menu D h_start h_end lower_sum upper_sum", list(limits()), 42)
    save("batches.csv", "N z primes composites T d kind first_mask score sites",
         list(batches()), 70)
