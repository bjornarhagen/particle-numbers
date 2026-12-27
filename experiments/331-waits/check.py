"""331. Alternating tails and the finite cube expansion by modular ranks."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRID = (Q(1, 16), Q(1, 4), Q(127, 128), Q(1), Q(129, 128), Q(4), Q(16))
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


class Scores:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def require(self, case, test, resolved, prediction):
        if not resolved:
            self.open.append((case, test))
        elif prediction:
            self.hits += 1
        else:
            self.misses.append((case, test))


def rows(name, fields):
    with (HERE / name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == fields.split()
        return [tuple(map(Q, row)) for row in reader]


def coefficient(i):
    # binom(1/2,i) * 4^i equals twice a signed Catalan number.
    c, rem = divmod(comb(2*i, i), 2*i-1)
    assert rem == 0
    return c if i % 2 else -c


def squares(j, a, s):
    """Enclose the squared error by keeping 192 and 193 omitted terms."""
    k = 8+4*a
    r2 = s/(2*k)
    w = ((1+Q(1, 2**j))**2-1)/(1+r2)
    factor = 2**(2+8*j*(a+2))*r2*(1+r2)
    t = w/4
    bound = factor*(coefficient(k+1)*t**(k+1))**2
    power = t.numerator**k
    partial = 0
    for i in range(k+1, k+194):
        power *= t.numerator
        partial = t.denominator*partial + coefficient(i)*power
        if i == k+192:
            assert partial > 0
            lower = factor*Q(partial, t.denominator**i)**2
    upper = factor*Q(partial, t.denominator**(k+193))**2
    assert bound*(1-w)**2 < lower < upper < bound
    return lower, upper, bound


def inside(units, low, high):
    assert units.denominator == 1 and units >= 0
    return units**2 <= low*2**200 and high*2**200 < (units+1)**2


def taylor(scores, details):
    table = iter(rows("taylor.csv", "j a K s error_100 bound_100"))
    for j in (4, 8, 16, 32, 64):
        for a in (0, 1, 2, 6):
            case = j, a
            k = 8+4*a
            intervals = {}
            valid = True
            for s in GRID:
                row = next(table)
                assert row[:4] == (j, a, k, s)
                lo, hi, bound = squares(j, a, s)
                intervals[s] = lo, hi, bound
                ok = inside(row[4], lo, hi) and inside(row[5], bound, bound)
                scores.require((*case, str(s)), "certified values", ok, True)
                valid &= ok
            at_one = intervals[1][2]
            scores.require(case, "bound peak", valid,
                           all(bound < at_one for s, (_, _, bound) in intervals.items() if s != 1))
            best = max(GRID, key=lambda s: intervals[s][0])
            lo, hi, _ = intervals[best]
            clear = all(lo > upper for s, (_, upper, _) in intervals.items() if s != best)
            threshold = Q(1, 64)**2
            settled = hi < threshold or lo >= threshold
            scores.require(case, "accuracy threshold", valid and clear and settled,
                           (hi < threshold) == (j >= k))
            if case == (4, 0) or j >= 16:
                expected = Q(129, 128) if j == 4 else 1
                scores.require(case, "error peak", valid and clear, best == expected)
            if details:
                print("j, a", *case, "peak s", best if clear else "unresolved",
                      "below 1/64", hi < threshold if settled and clear else "unresolved")
    assert next(table, None) is None


def rank(forms, p):
    basis = {}
    for row in forms:
        for i in range(len(row)):
            if row[i] == 0:
                continue
            if i not in basis:
                basis[i] = row
                break
            pivot = basis[i]
            row = tuple((pivot[i]*x-row[i]*y) % p for x, y in zip(row, pivot))
    return len(basis)


def centered(k, p):
    vertices = 2**k
    rows = [(1, *(i >> j & 1 for j in range(k))) for i in range(vertices)]
    terms = []
    for mask in range(2**vertices):
        h = rank((row for i, row in enumerate(rows) if mask & (1 << i)), p)
        degree = mask.bit_count()
        terms.append((-1)**degree * p**(degree-h))
    # Use one common denominator per prime for every centered moment.
    numerators = {}
    for mask in range(2**vertices):
        t = mask
        total = terms[0]
        while t:
            total += terms[t]
            t = (t-1) & mask
        if 1 <= mask.bit_count() <= 3:
            assert total == 0
        if total:
            numerators[mask] = total*(p-1)**(vertices-mask.bit_count())
    return numerators, (p-1)**vertices


def cube_rows(k):
    full = 2**(2**k)-1
    local = {p: centered(k, p) for p in PRIMES}
    common = {p: Q(sum(weights.values()), den) for p, (weights, den) in local.items()}
    result = {}
    union = {0: 1}
    scale = 1
    singles = simple = Q(0)
    for p, z in zip(reversed(PRIMES), reversed((1,)+PRIMES[:-1])):
        weights, den = local[p]
        scale *= den
        singles += Q(weights.get(full, 0), den)
        simple += Q(1, p**(k+1))
        fresh = {}
        for u, x in union.items():
            for t, y in weights.items():
                fresh[u|t] = fresh.get(u|t, 0) + x*y
        union = fresh
        small = prod(common[q] for q in PRIMES if q <= z)
        factor = Q(union[full], scale)
        result[z] = k, z, small, factor*small, factor, singles, simple
    return result


def complementary_squares(z, value, single):
    """Post-score explanation only. Keep these calculations out of the score."""
    primes = [p for p in PRIMES if p > z]
    pairs = [(p, q) for p in primes for q in primes if p < q]
    formula = 12*sum(Q(1, ((p-1)*(q-1))**3) for p, q in pairs)
    squares = {}
    for p in primes:
        weights, den = centered(3, p)
        squares[p] = {t: Q(v, den) for t, v in weights.items() if t.bit_count() == 4}
        assert len(squares[p]) == 12
    direct = sum(v*squares[q][255 ^ t] for p, q in pairs for t, v in squares[p].items())
    assert direct == formula
    print("Post-score squares z", z, "share of mixed terms", f"{float(direct/(value-single)):.9f}",
          "one-prime share with just these added", f"{float(single/(single+direct)):.9f}")


def cubes(scores, details):
    table = iter(rows("cubes.csv", "k z small full remaining single simple"))
    for k in (2, 3):
        computed = cube_rows(k)
        for z in (1,)+PRIMES[:-1]:
            case = k, z
            row = computed[z]
            agree = next(table) == row
            value, single, simple = row[-3:]
            scores.require(case, "cube values", agree, all(x > 0 for x in row[2:]))
            if k == 2:
                alternative = prod(1+Q(1, (p-1)**3) for p in PRIMES if p > z)-1
                scores.require(case, "square control", agree, value == alternative)
            if z == 29:
                scores.require(case, "one prime left", agree, value == single)
            else:
                scores.require(case, "positive mixed terms", agree, value > single)
            scores.require(case, "single above simple", agree, single > simple)
            if z >= (5 if k == 2 else 13):
                threshold = 99 if k == 2 else 95
                scores.require(case, "one-prime share", agree, 100*single > threshold*value)
            if details:
                print("k, z", *case, "one-prime share", f"{float(single/value):.9f}",
                      "single/simple", f"{float(single/simple):.9f}")
                if k == 3 and z in (13, 17):
                    complementary_squares(z, value, single)
    assert next(table, None) is None


def check(details):
    scores = Scores()
    taylor(scores, details)
    cubes(scores, details)
    print("331 checked 140 phase errors and 22 complete-period cube averages.")
    print("Hits", scores.hits)
    print("Misses", len(scores.misses), scores.misses)
    print("Unresolved", len(scores.open), scores.open)
    if scores.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
