"""394. Independent moment integrals, decision trees and golden-angle budget checks."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, groupby, product
from math import ceil, comb, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
EMPTY = (0, 0, 0, 0)
ACTIONS = tuple(product(range(4), repeat=2))


def records(name, header, count):
    with (BASE/name).open(encoding="ascii", newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        rows = list(data)
    assert len(rows) == count
    return rows


@cache
def increase(state, phase, n, plus):
    new = list(state)
    new[phase] += plus
    new[(phase+2) % 4] += n-plus
    return tuple(new)


def polynomial(r, pos, neg):
    # Powers of a single coordinate in (2r+2x)^pos (2r-2x)^neg.
    coeff = [1]
    for sign in [2]*pos + [-2]*neg:
        coeff = [2*r*x+sign*y for x, y in zip(coeff+[0], [0]+coeff)]
    return coeff[::2]


@cache
def weight(r, h):
    cosine = polynomial(r, h[0], h[2])
    sine = polynomial(r, h[3], h[1])
    total = Q()
    for j, x in enumerate(cosine):
        for k, y in enumerate(sine):
            total += Q(x*y*factorial(2*j)*factorial(2*k),
                       4**(j+k)*factorial(j)*factorial(k)*factorial(j+k))
    assert total.denominator == 1 and 0 < total <= (4*r)**sum(h)
    return total.numerator


def optimize(r, depth):
    @cache
    def loss(left, right):
        return min(weight(r, left), weight(r, right))

    @cache
    def tree(left, right):
        if sum(left) == depth:
            return loss(left, right)
        best = None
        for x, y in ACTIONS:
            both = (tree(increase(left, x, 1, 0), increase(right, y, 1, 0))
                    + tree(increase(left, x, 1, 1), increase(right, y, 1, 1)))
            if best is None or both < best:
                best = both
        return best

    def total(schedule):
        states = [(EMPTY, EMPTY, 1)]
        for (x, y), group in groupby(schedule):
            n = len(list(group))
            states = [(increase(l, x, n, k), increase(h, y, n, k), m*comb(n, k))
                      for l, h, m in states for k in range(n+1)]
        assert sum(m for _, _, m in states) == 2**depth
        return sum(m*loss(l, h) for l, h, m in states)

    half = [(x, y) for x, y in ACTIONS if y < 2]
    fixed = min(map(total, combinations_with_replacement(half, depth)))
    adaptive = tree(EMPTY, EMPTY)
    loss.cache_clear()
    tree.cache_clear()
    den = 2*(4*r)**depth
    return 1-Q(fixed, den), 1-Q(adaptive, den)


def products(r, b):
    total = 0
    for signs in product((-1, 1), repeat=b//2):
        plus = minus = 1
        for s in signs:
            plus *= 2*r*r+s
            minus *= 2*r*r-s
        total += max(plus, minus)
    return Q(total, 2*(4*r*r)**(b//2))


def check_pairs(misses, details):
    rows = iter(records("pairs.csv", "r b pairs fixed adaptive", 24))
    for r in (1, 2, 4):
        first_gain = 0
        prev = [Q(1, 2)]*3
        for b in range(1, 9):
            scores = [products(r, b), *optimize(r, b)]
            row = next(rows)
            assert row == list(map(str, [r, b, *scores]))
            assert scores == sorted(scores) and scores[-1] < 1
            assert all(x >= y for x, y in zip(scores, prev))
            if b < 3:
                assert scores[0] == scores[-1]
            if b == 3 and scores != prev:
                misses.append(("third", r))
            if scores[1] < scores[2] and not first_gain:
                first_gain = b
            if b == 4 and r == 1 and scores[1] == scores[2]:
                misses.append("fourth")
            prev = scores
            if details:
                print("394 pair", *row, flush=True)
        if not first_gain:
            misses.append(("gain", r))
        if scores[0] == scores[1]:
            misses.append(("eighth", r))


class Uncertain(Exception):
    pass


def constants(unit):
    a, b = 2*unit, 3*unit
    while b-a > 1:
        test = (a+b)//2
        if test*test < 5*unit**2:
            a = test
        else:
            b = test
    width = Q(3*unit-b, 2*unit), Q(3*unit-a, 2*unit)
    low = high = Q()
    for q in (2, 3):
        total = Q()
        for i in range(unit.bit_length()):
            delta = Q(4*(-1)**i, (2*i+1)*q**(2*i+1))
            total += delta
            if abs(delta) < Q(1, unit):
                break
        low += min(total, total-delta)
        high += max(total, total-delta)
    return width, (low, high)


def contrast_squared(m, width, pi, unit):
    left, right = [m*w for w in width]
    k = floor(left+Q(1, 2))
    if left <= k <= right or right >= k+Q(1, 2):
        raise Uncertain
    small, large = sorted([abs(left-k), abs(right-k)])
    x = floor(pi[0]*(Q(1, 2)-large)*unit)
    y = ceil(pi[1]*(Q(1, 2)-small)*unit)
    assert 0 < x < y < 2*unit
    lo = hi = tlo = thi = unit
    # Enclose terms in the cosine series in units of 1/unit.
    for j in range(1, unit.bit_length()+1):
        div = 2*j*(2*j-1)*unit*unit
        tlo = tlo*x*x//div
        thi = -((-thi*y*y)//div)
        if j % 2:
            lo -= thi
            hi -= tlo
        else:
            lo += tlo
            hi += thi
        if thi <= 2:
            # From this point on terms decrease. Bound the alternating tail.
            lo -= thi
            hi += thi
            break
    else:
        raise Uncertain
    assert lo > 0
    return (Q(lo, unit)/(pi[1]*right))**2, (Q(hi, unit)/(pi[0]*left))**2


def exact_ceiling(lo, hi):
    value = ceil(hi)
    if not value-1 < lo <= hi <= value:
        raise Uncertain
    return value


def check_blocks(rows, bits, details):
    unit = 1 << bits
    width, pi = constants(unit)
    nums = [0, 1]
    while len(nums) <= 18:
        nums.append(nums[-1]+nums[-2])
    misses = []
    hidden = []
    last = 2
    rows = iter(rows)
    for j in range(6, 19):
        m = nums[j]
        a, b = contrast_squared(m, width, pi, unit)
        k = exact_ceiling(1/b, 1/a)
        assert (k-1)*b < 1 <= k*a and k > last
        if j >= 10 and not Q(729, 1000) < Q(k, m**4) < Q(73, 100):
            misses.append(("scale", j))
        if j > 11 and not Q(137, 20) < Q(k, last) < Q(343, 50):
            misses.append(("ratio", j-1))
        last = k
        base = exact_ceiling(4/b, 4/a)
        powers = [2]+[16**i for i in range(1, 14)]
        prev = None
        for index, size in enumerate(powers+[k-1, k]):
            g0, g1 = a*min(1, size*a), b*min(1, size*b)
            lo, hi = 4/g1, 4/g0
            if size >= k:
                assert (lo, hi) == (4/b, 4/a)
            elif lo <= 4/a:
                raise Uncertain
            if prev and index < len(powers):
                if prev != (lo, hi) and hi >= prev[0]:
                    raise Uncertain
            prev = (lo, hi)
            q = exact_ceiling(lo, hi)
            lower = exact_ceiling(lo/44, hi/44)
            upper = exact_ceiling(lo*1048576, hi*1048576)
            assert 0 < lower <= q <= upper
            row = next(rows)
            assert row == list(map(str, [j, m, size, k, base, q, lower, upper]))
            if index == len(powers) and q == base:
                hidden.append(j)
            if details and index >= len(powers):
                print("394 block", *row)
    if not hidden:
        misses.append("hidden")
    if details:
        print("394 rounded ties", hidden)
    return misses


def main(details):
    misses = []
    check_pairs(misses, details)
    rows = records("blocks.csv", "j M B K Q Q_B lower upper", 208)
    for bits in (208, 416, 832):
        try:
            misses.extend(check_blocks(rows, bits, details))
            print("394 checked 24 sign rows and 208 golden-angle costs")
            print("Forecast misses", misses)
            return
        except Uncertain:
            if details:
                print("394 refining above", bits, "bits")
    raise ArithmeticError("Unresolved rounding")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
