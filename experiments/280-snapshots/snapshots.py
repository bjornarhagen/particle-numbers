"""Shortest collision-free paths for the two-frame site transition."""
from collections import Counter, defaultdict, deque
import csv
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def neighbors(n, k, state):
    for a in range(n):
        if state & (1 << a):
            for step in (-1, 1):
                w, b = divmod(a+step, n)
                if state & (1 << b):
                    continue
                sign = -1 if w and k % 2 == 0 else 1
                yield state ^ (1 << a) ^ (1 << b), w, sign


def shortest(edges, start):
    lengths = {start: 0}
    coeffs = {start: Counter({0: 1})}
    pending = deque([start])
    while pending:
        src = pending.popleft()
        length = lengths[src]+1
        for dst, w, sign in edges[src]:
            if dst not in lengths:
                lengths[dst] = length
                coeffs[dst] = Counter()
                pending.append(dst)
            if lengths[dst] == length:
                for exponent, value in coeffs[src].items():
                    coeffs[dst][exponent+w] += sign*value
    return lengths, coeffs


def forecast(n, rows, cols):
    offset = 0
    levels = []
    for j in range(n):
        offset += ((cols >> j) & 1)-((rows >> j) & 1)
        levels.append(offset)
    assert offset == 0
    levels.sort()
    wraps = {-levels[n//2], -levels[(n-1)//2]}
    costs = {sum(abs(x+w) for x in levels) for w in wraps}
    assert len(costs) == 1
    return costs.pop(), wraps


def evaluation(coeffs, power):
    # exp(i n φ) = i^power. The wrap monomial uses its reciprocal.
    re = im = 0
    for w, value in coeffs.items():
        angle = -power*w % 4
        re += value*(1, 0, -1, 0)[angle]
        im += value*(0, 1, 0, -1)[angle]
    return re*re+im*im


def minor_cases(record):
    all_unequal = 0
    for n in range(3, 9):
        total = tied = unequal = max_length = 0
        min_square = 1 << 100
        failures = {}
        m = n//2
        small = Fraction(1, 4*(2*n)**(m*m+1))
        for k in range(1, m+1):
            masks = sorted(sum(1 << j for j in s) for s in combinations(range(n), k))
            edges = {s: list(neighbors(n, k, s)) for s in masks}
            for cols in masks:
                lengths, poly = shortest(edges, cols)
                for rows in masks:
                    total += 1
                    coeffs = poly[rows]
                    length = lengths[rows]
                    max_length = max(length, max_length)
                    predicted, wraps = forecast(n, rows, cols)
                    ok = (length == predicted <= m*m and wraps == set(coeffs)
                          and max(wraps)-min(wraps) <= 1
                          and len(wraps) <= (1 if n % 2 else 2)
                          and all((1-2*((k-1)*w % 2))*v > 0 for w, v in coeffs.items()))
                    sq = evaluation(coeffs, 1-n % 2)
                    tail = (2*n)**(length+1)*small/(1-2*n*small)
                    min_square = min(sq, min_square)
                    ok &= sq >= 1 and tail < 1
                    if len(coeffs) == 2:
                        tied += 1
                        unequal += len(set(map(abs, coeffs.values()))) == 2
                    if n % 2 == 0:
                        if (rows, cols) == (1 << m, 1):
                            failures["minus"] = evaluation(coeffs, 2)
                        if (rows, cols) == (2+(1 << (n-1)), 1+(1 << m)):
                            failures["plus"] = evaluation(coeffs, 0)
                    powers = " ".join(f"{w}:{coeffs[w]}" for w in sorted(coeffs))
                    yield n, k, cols, rows, length, powers, int(ok)
        control = [total, tied, unequal, max_length, min_square, small]
        if n % 2 == 0:
            control.extend([failures["plus"], failures["minus"]])
        record("paths", n, 0, control, min_square >= 1 and not any(failures.values()))
        all_unequal += unequal
    record("unequal", 8, 0, [all_unequal], all_unequal > 0)


def gap_cases(record):
    for n in range(3, 25):
        r = comb(2*n-2, n-1)
        B = 1+(2*n-3)*comb(r, 2)
        bound = Fraction(1, 4*(2*n)**((n//2)**2+1))
        ok = (8*bound < 6 and 0 < bound < Fraction(1, 4)
              and Fraction(1, 4)+Fraction(B, 2*B) == Fraction(3, 4)
              and B > (2*n-3)*r*(r-1)//2)
        record("menu", n, 0, [r, B, bound], ok)

        # π/(4n) units. Keep the zero-twist test even where repeated.
        for case, a in enumerate([0, 1, *(2*n-4*c for c in range(n))]):
            c = Fraction(2*n-a, 4)
            tied = singles = failures = 0
            ok = True
            for h in range(1, n):
                keys = []
                groups = defaultdict(set)
                for k in range(n):
                    angle = a+4*h+8*k
                    key = min(angle % (8*n), (4*n-angle) % (8*n))
                    keys.append(key)
                    groups[key].add(k)
                singles += sum(len(g) == 1 for g in groups.values())
                tied += sum(len(g) == 2 for g in groups.values())
                for k in range(n):
                    group = groups[keys[k]]
                    expected = {k}
                    if c.denominator == 1:
                        expected.add((int(c)-h-k) % n)
                    ok &= group == expected
                    if len(group) == 2:
                        ok &= (a+4*h+8*k) % (4*n) != 2*n
                    dead = keys[k] == keys[k-h]
                    ok &= dead == ((a+8*k) % (4*n) == 2*n)
                    failures += dead
            inner = 0
            if c.denominator == 1:
                inner = sum((j+1)*(1+(int(c)-j) % n) for j in range(n))
                ok &= inner < sum(j*j for j in range(1, n+1))
            else:
                ok &= failures == tied == 0
            record("gaps", n, case, [a, c, singles, tied, failures, inner], ok)


def illustrations(record):
    for entry, (x, y) in enumerate([(0, 5), (-3, 4)]):
        full = [(10+x)**2+y*y, (x-5)**2+y*y, (x-5)**2+y*y]
        assert all(full)
        out = []
        for u, v in [(1, 0), (0, 1), (-1, 0)]:
            a = (u-1)*(10+x)-v*y
            b = (u-1)*y+v*(10+x)
            data = [Fraction((3*p+a)**2+(3*q+b)**2, 675)
                    for p, q in [(5, 0), (5, 0), (x, y)]]
            assert sum(data) == 1
            out.extend(data)
        # All off-diagonal entries at w=i have numerator i−1, and
        # all diagonal entries 2+i. Complementary minors by unitarity.
        common = [Fraction(1, 3)]*3+[Fraction(j, 27) for j in (1, 1, 25)]
        last = [Fraction(17, 27), Fraction(109, 135)][entry]
        minor_squares = [Fraction(2, 9), Fraction(5, 9)]
        record("three", 3, entry, [*full, *out, *minor_squares],
               out[:6] == common and out[-1] == last and min(minor_squares) > 0)

    for den in [4, 64]:
        u = Fraction(1, den)
        a, b = (3, 1, u), (1, 3, u)
        power = sum(x*x for x in a)
        d2 = 1-(sum(x*y for x, y in zip(a, b))/power)**2
        error = sum(abs(x*y-r*s) for j, (x, r) in enumerate(zip(a, b))
                    for k, (y, s) in enumerate(zip(a, b)) if j != k)/power
        margins = [3-1-u, Fraction(3, 2)-1-u]
        record("noise", 3, den, [d2, error, *margins],
               d2 > Fraction(49, 100) and error == 8*u/power and min(margins) > 0)


def run():
    controls = []

    def record(kind, n, case, entries, ok):
        controls.append((kind, n, case, " ".join(map(str, entries)), int(ok)))

    minors = list(minor_cases(record))
    gap_cases(record)
    illustrations(record)
    for name, header, data in [
        ("minors", "n k cols rows length powers passed", minors),
        ("controls", "kind n case values passed", controls),
    ]:
        with (HERE/(name+".csv")).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
        print("280", name, len(data), "misses", [r[:-1] for r in data if not r[-1]])
    print("280 unequal-count control", controls[6])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
