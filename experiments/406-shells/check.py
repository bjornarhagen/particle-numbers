"""406. Verify the classroom lamps by expanding and folding polynomials."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert len(table) == count+1 and table[0] == columns.split()
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def square(poly):
    result = [0]*(2*len(poly)-1)
    for i, x in enumerate(poly):
        if x:
            for j, y in enumerate(poly):
                result[i+j] += x*y
    return result


def expand(m):
    size = m**2
    shells = []
    for zero, copies, limit in ((1, 2, m), (0, 2, m), (1, 1, m),
                                 (1, 2, m-1), (1, 2, m//2)):
        theta = [zero]+[0]*size
        for j in range(1, limit+1):
            theta[j*j] = copies
        shells.append(square(square(theta)))
    terms = (size+1)//2
    baseline = [0]*(4*size+1)
    baseline[2] = 24
    for index in range(2*terms-1):
        baseline[2*index+1] = 16*(terms-abs(index-terms+1))
    scale = sum(shells[0])+sum(baseline)
    assert scale == (2*m+1)**4 + 16*terms**2 + 24
    residuals = [[x-y for x, y in zip(poly, baseline)] for poly in shells]
    return residuals, baseline, scale


def fold(poly, period):
    out = [0]*period
    for k, value in enumerate(poly):
        out[k % period] += value
    return out


def check_lamps(m, rows, primes, test, details):
    size = m*m
    residuals, base, scale = expand(m)
    full, zero, signs, less, half = residuals
    short = fold(full, 4*size-2)
    counts = range(1, size+1)
    for n in counts:
        point_counts = [poly[n]+base[n] for poly in residuals]
        h, label = full[n], int(n in primes)
        extra = short[n]-h
        expected = (m, n, label, point_counts[0], base[n],
                    h, zero[n], signs[n], less[n], half[n], extra)
        test((m, n), "lamp", list(map(str, expected)) == next(rows))
        if details:
            print(*expected)
        assert base[n] == (8*(n+1) if n % 2 else 24 if n == 2 else 0)
        test((m, n), "prime", (h == 0) == bool(label))
        test((m, n), "signed", h == -8 if n == 1 else h == 0 if label else h >= 24)
        test((m, n), "remove top", less[n] == h-8*(n == size) and (less[n] == 0) == bool(label))
        test((m, n), "extra", extra == 16*(n == 2))
        if n % 8 == 7:
            test((m, n), "three squares", zero[n] == h)
        if n in (19, 49):
            target = (160, 64, 16) if n == 19 else (456, 256, 44)
            test((m, n), "points", tuple(point_counts[:3]) == target, True)
    test(m, "eight without zero", zero[8] == 0)
    test(m, "prime without zero",
         all((zero[n] == 0) == (n % 8 == 7) for n in counts if n in primes), True)
    test(m, "nonnegative", all(signs[n] for n in counts), True)
    test(m, "half prime", any(half[n] for n in counts if n in primes), True)
    test(m, "half composite",
         any(half[n] == 0 for n in counts if n > 1 and n not in primes), True)
    return full, scale


def precision(bound):
    capacity = (bound.denominator-1)//bound.numerator
    bits = capacity.bit_length()
    assert F(1, 2**bits) <= bound < F(2, 2**bits)
    return bits


def check_budget(m, r, full, scale, primes, rows, test, details):
    size = m*m
    j = 4*size
    coefficients = []
    factor = F(1, scale)
    for h in full:
        coefficients.append(h*factor)
        factor *= r
    scan = fold(coefficients, j)
    short = fold(coefficients, j-2)
    sigma = F(8, scale)*r**size
    threshold = (sigma/2)**2
    p = precision(sigma/(160*size))
    b = precision(threshold/4)
    movement = F(40*size, 2**p)
    detector = F(1, 2**b)
    assert movement <= sigma/4 and detector <= sigma**2/16
    scores = {}
    for n in range(1, size+1):
        amp = abs(scan[n])
        test((m, r, n), "mean", scan[n] == F(full[n], scale)*r**n)
        expected = F(16, scale)*r**j if n == 2 else scan[n]
        test((m, r, n), "alias", short[n] == expected)
        if amp:
            scores[n] = amp**2
        if n in primes:
            safe = (amp+movement)**2+detector < threshold
        else:
            safe = max(0, amp-movement)**2-detector > threshold
        test((m, r, n), "errors", safe)
    minimum = min(scores.values())
    winners = sorted(n for n, score in scores.items() if score == minimum)
    alias = short[2]**2
    lit = int(alias > threshold)
    row = (m, r, j, scale, sigma, threshold, p, b, minimum,
           winners[0], len(winners), alias, lit)
    test((m, r), "budgets", list(map(str, row)) == next(rows))
    if details:
        print(*row)
    test((m, r), "minimum", minimum >= sigma**2)
    test((m, r), "two lit", lit == (r == 1), True)
    if r == 1:
        test(m, "one dimmest", winners == [1], True)
        if m == 10:
            test(m, "position bits", p < 30, True)
            test(m, "brightness bits", b < 35, True)
    elif r == F(1, 2):
        test(m, "last dimmest", size in winners, True)
    elif m == 10:
        test(m, "late minimum", winners[0] > 80, True)
    return p, b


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

    lamps = read("lamps.csv", "M n prime points subtract residual no_zero nonnegative "
                 "one_less half extra", 229)
    budgets = read("budgets.csv", "M r J C sigma threshold p b minimum first ties "
                   "shorter_two lit", 12)
    entries = range(2, 101)
    primes = set(entries)-{a*b for a in entries for b in entries}
    for m in (4, 7, 8, 10):
        full, scale = check_lamps(m, lamps, primes, test, details)
        costs = [check_budget(m, r, full, scale, primes, budgets, test, details)
                 for r in (F(1), F(7, 8), F(1, 2))]
        p, b = costs[0]
        test(m, "bit increases", costs[2] == (p+m*m, b+2*m*m))
    print("406 checked 229 lamps and 12 error budgets.")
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
