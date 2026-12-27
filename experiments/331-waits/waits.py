"""331. Binomial errors at the end of a block and complete-period cube averages."""
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNITS = 1 << 100
RADII = (Q(1, 16), Q(1, 4), Q(127, 128), Q(1), Q(129, 128), Q(4), Q(16))


def scaled_root(value, scale):
    return isqrt(value.numerator*scale**2 // value.denominator)


def roots(value):
    mesh = 1 << 3072
    base = scaled_root(value, mesh)
    return Q(base, mesh), Q(base+1, mesh)


def taylor(j, a, s):
    x = 2**(4*j)
    h = 2**(3*j)
    degree = 4*(a+2)
    ratio = s/(2*degree)
    w = Q((x+h)**2-x*x, x*x)/(1+ratio)
    multiplier = 2*x**(a+2)
    term = polynomial = Q(1)
    for i in range(1, degree+2):
        term *= w*Q(3-2*i, 2*i)
        if i <= degree:
            polynomial += term
    # term is now the positive first omitted term.
    prefactor = ratio*(1+ratio)
    low, high = roots(prefactor)
    small, large = roots(1+w)
    assert small > polynomial
    lower = multiplier*low*(small-polynomial)
    upper = multiplier*high*(large-polynomial)
    bound_sq = multiplier**2*prefactor*term**2
    assert bound_sq*(1-w)**2 < lower**2 <= upper**2 < bound_sq
    assert int(lower*UNITS) == int(upper*UNITS)
    return j, a, degree, s, int(lower*UNITS), scaled_root(bound_sq, UNITS)


def endpoint_rows():
    for j in (4, 8, 16, 32, 64):
        for a in (0, 1, 2, 6):
            for s in RADII:
                yield taylor(j, a, s)


def factors(k, p):
    vertices = 1 << k
    all_bits = (1 << vertices)-1
    counts = [0]*(all_bits+1)
    for steps in product(range(p), repeat=k):
        offsets = [0]
        for h in steps:
            offsets += [u+h for u in offsets]
        # For each possible start, mark precisely the vertices at zero.
        zeros = [0]*p
        for i, v in enumerate(offsets):
            zeros[-v % p] |= 1 << i
        for missing in zeros:
            counts[all_bits ^ missing] += 1
    assert sum(counts) == p**(k+1)
    # Replace exact counts by numbers of supersets for each mask.
    for j in range(vertices):
        bit = 1 << j
        for mask in range(all_bits+1):
            if not mask & bit:
                counts[mask] += counts[mask | bit]
    ordinary = [Q(c, p**(k+1))*Q(p, p-1)**mask.bit_count()
                for mask, c in enumerate(counts)]
    centered = ordinary.copy()
    for j in range(vertices):
        bit = 1 << j
        for mask in range(all_bits+1):
            if mask & bit:
                centered[mask] -= centered[mask ^ bit]
    assert all(not c for mask, c in enumerate(centered) if 1 <= mask.bit_count() <= 3)
    return ordinary, centered[-1]


def cubes():
    primes = [p for p in range(2, 32) if all(p % d for d in range(2, p))]
    for k in (2, 3):
        models = {p: factors(k, p) for p in primes}
        size = 1 << (1 << k)
        for z in [1]+primes[:-1]:
            small = prod((models[p][0][-1] for p in primes if p <= z), start=Q(1))
            large = [p for p in primes if p > z]
            remaining = sum((-1)**mask.bit_count() *
                            prod(models[p][0][mask] for p in large) for mask in range(size))
            single = sum(models[p][1] for p in large)
            simple = sum(Q(1, p**(k+1)) for p in large)
            if k == 2:
                assert remaining == prod(1+Q(1, (p-1)**3) for p in large)-1
            if z == 29:
                assert remaining == single
            yield k, z, small, small*remaining, remaining, single, simple


def save(name, columns, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def run():
    save("taylor.csv", "j a K s error_100 bound_100", endpoint_rows())
    save("cubes.csv", "k z small full remaining single simple", cubes())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
