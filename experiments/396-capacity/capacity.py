"""396. Enclose the two sign rates and optimize small exact recovery scores."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
ZERO = (0, 0)
ONE = (1, 0)


def log_bounds(x):
    a = (x-1)/(x+1)
    middle = 2*sum(a**(2*j+1)/(2*j+1) for j in range(200))
    tail = 2*abs(a)**401/(401*(1-a*a))
    return middle-tail, middle+tail


def ratio(numerator, denominator):
    assert min(numerator) > 0 and min(denominator) > 0
    return numerator[0]/denominator[1], numerator[1]/denominator[0]


def rounded(bounds, function):
    a, b = map(function, bounds)
    assert a == b
    return a


def rates():
    bits = log_bounds(F(2))
    target = tuple(100*x for x in bits)
    scale = 1 << 120
    for j in range(1, 9):
        v = F(j, 8)
        root = isqrt(floor((1-v*v)*scale**2))
        lo, hi = F(root, scale), F(root+1, scale)
        fixed = (1-hi+log_bounds((1+lo)/2)[0], 1-lo+log_bounds((1+hi)/2)[1])
        if v < 1:
            adaptive = tuple(((1+v)*a+(1-v)*b)/2
                             for a, b in zip(log_bounds(1+v), log_bounds(1-v)))
        else:
            adaptive = bits
        data = (fixed, adaptive, ratio(adaptive, fixed))
        digits = [rounded(row, lambda x: floor(10**8*x)) for row in data]
        yield (v, *digits, rounded(ratio(target, fixed), ceil),
               rounded(ratio(target, adaptive), ceil) if v < 1 else 100)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def larger(x, y):
    """Compare x to y in the ordered field with basis 1,sqrt(2)."""
    a, c = x[0]-y[0], x[1]-y[1]
    if c > 0:
        return a >= 0 or 2*c*c > a*a
    return a > 0 and a*a > 2*c*c


def advance(weights, law):
    return tuple((a*u+2*c*w, a*w+c*u) for (a, c), (u, w) in zip(weights, law))


def terminal(weights):
    best = weights[0]
    for value in weights[1:]:
        if larger(value, best):
            best = value
    return best


def optimum(choices):
    """Choices arrive in the required tie order."""
    best, count, first = None, 0, None
    for item, value in choices:
        if best is None or larger(value, best):
            best, count, first = value, 1, item
        elif best == value:
            count += 1
    return best, count, first


def menu(n, b):
    twice_cos = ((2, 0), (0, 1), ZERO, (0, -1), (-2, 0), (0, -1), ZERO, (0, 1))
    laws = []
    for j in range(1, n//2+1):
        for k in range(n//2):
            row = [twice_cos[(m*j-k)*(8//n) % 8] for m in range(n, 2*n)]
            laws.append(tuple(tuple((2*b+s*a, s*c) for a, c in row) for s in (1, -1)))
    return laws


def scores(n, b):
    laws = menu(n, b)
    start = (ONE,)*n

    def fixed(schedule):
        total = ZERO
        for signs in product((0, 1), repeat=len(schedule)):
            weights = start
            for i, sign in zip(schedule, signs):
                weights = advance(weights, laws[i][sign])
            total = add(total, terminal(weights))
        return total

    @lru_cache(None)
    def adaptive(weights, remaining):
        if not remaining:
            return terminal(weights), 0, None

        def branch(law):
            return adaptive(advance(weights, law), remaining-1)[0]

        return optimum((j, add(branch(plus), branch(minus)))
                       for j, (plus, minus) in enumerate(laws, 1))

    for d in range(1, 5):
        schedules = combinations_with_replacement(range(len(laws)), d)
        fixed_value, fixed_ties, first = optimum((s, fixed(s)) for s in schedules)
        adaptive_value, adaptive_ties, root = adaptive(start, d)
        code = 0
        for i in first:
            code = 32*code+i+1
        yield (n, b, d, n*(4*b)**d, *fixed_value, *adaptive_value,
               fixed_ties, code, adaptive_ties, root)
    adaptive.cache_clear()


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    save("rates.csv", "v I C ratio fixed100 adaptive100", list(rates()), 8)
    rows = [row for n in (4, 8) for b in (2, 1) for row in scores(n, b)]
    save("counts.csv", "N b d denominator fixed_a fixed_c adaptive_a adaptive_c "
         "fixed_ties fixed_first adaptive_ties adaptive_first", rows, 16)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
