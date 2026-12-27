"""334. Independent angular-cell overlaps and critical-residue controls."""
import argparse
import csv
from fractions import Fraction as Q
from math import lcm
from pathlib import Path


BASE = Path(__file__).resolve().parent


class Tests:
    def __init__(self):
        self.passed = 0
        self.missed = []
        self.open = []

    def score(self, case, label, agree, result):
        if not agree:
            self.open.append((case, label))
        elif result:
            self.passed += 1
        else:
            self.missed.append((case, label))


def table(name, columns, keys):
    rows = {}
    with (BASE / name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        for row in reader:
            key = tuple(row[:keys])
            assert key not in rows
            rows[key] = tuple(row[keys:])
    return rows


def classroom(n):
    z = 0
    while 2**((z+1)**2) <= n**10:
        z += 1
    assert 2**(z*z) <= n**10
    divisors = []
    for i in range(2, 1025):
        if all(i % p for p in divisors if p*p <= i):
            divisors.append(i)
    first = next(p for p in divisors if p > z)
    small = [p for p in divisors if p <= z]
    remaining = [p for p in divisors if p > z]
    hist = {q: ([0]*q, [0]*q) for q in range(2, 32)}
    assert 2*n <= 1024**2
    for x in range(n, 2*n):
        if any(x % p == 0 for p in small):
            continue
        composite = 0
        for p in remaining:
            if p*p > x:
                break
            if x % p == 0:
                composite = 1
                break
        for q, rows in hist.items():
            rows[composite][x % q] += 1
    return z, first, divisors, hist


def overlap(eps, first, second):
    q = len(first)
    cells = lcm(eps.denominator, q)
    radius = int(cells*eps)

    def spread(hist):
        amounts = [0]*cells
        for j, count in enumerate(hist):
            center = j*(cells//q)
            for t in range(center-radius, center+radius):
                amounts[t % cells] += count
        assert sum(amounts) == sum(hist)*2*radius
        return amounts

    x, y = spread(first), spread(second)
    n, m = sum(x), sum(y)
    tv = 1-Q(sum(min(u*m, v*n) for u, v in zip(x, y)), n*m)
    arc = range(-radius, radius)
    delta = Q(sum(y[i] for i in arc), m)-Q(sum(x[i] for i in arc), n)
    assert abs(delta) <= tv <= 1
    if eps == Q(1, 64):
        n, m = sum(first), sum(second)
        assert tv == Q(sum(abs(u*m-v*n) for u, v in zip(first, second)), 2*n*m)
    return tv, delta


def angle_rows(n, eps, z, p, primes, hist, saved, tests):
    estimates = {}
    for q, (positive, negative) in hist.items():
        divisors = [r for r in primes if q % r == 0]
        units = [all(j % r for r in divisors) for j in range(q)]
        kept = [all(j % r for r in divisors if r <= z) for j in range(q)]
        tv, gap = overlap(eps, positive, negative)
        ideal, _ = overlap(eps, units, kept)
        if max(divisors) <= z:
            assert ideal == 0
        if q == p:
            common = sum(max(0, 1-Q(min(j, p-j), p)/(2*eps)) for j in range(1, p))
            assert ideal == (1-common/Q(p-1))/p
            if eps == Q(1, 64):
                assert gap == Q(negative[0], sum(negative))
        if q == 2*p:
            assert ideal == estimates[p][2]
        size = sum(positive), sum(negative)
        adjusted = ideal*sum(size)/size[1]
        key = tuple(map(str, (n, z, p, q, eps)))
        actual = tv, gap, ideal, adjusted
        agree = saved.pop(key) == tuple(map(str, (*size, *actual)))
        tests.score((n, q, str(eps)), "angle values", agree, True)
        estimates[q] = (*actual, agree)
    return estimates


def angles(tests, details):
    saved = table("angles.csv", "N z p q epsilon primes composites tv zero ideal adjusted", 5)
    for n in (1024, 8192, 65536, 524288):
        z, p, primes, hist = classroom(n)
        for eps in (Q(1, 64), Q(1, 16)):
            values = angle_rows(n, eps, z, p, primes, hist, saved, tests)
            top = max(row[0] for row in values.values())
            winners = [q for q, row in values.items() if row[0] == top]
            valid = all(row[-1] for row in values.values())
            tv, gap, ideal, adjusted, ok = values[p]
            case = n, str(eps)
            if n < 65536 and eps == Q(1, 64):
                known = (29, Q(4671, 13289)) if n == 1024 else (13, Q(13, 83))
                tests.score(case, "reported winner", valid, (min(winners), top) == known)
                if n == 8192:
                    tests.score(case, "whole gap at zero", ok, tv == gap)
            if n >= 65536:
                tests.score(case, "menu", valid, tv == top)
                tests.score(case, "zero share", ok, 100*gap >= 95*tv)
                tests.score(case, "adjusted", ok, abs(tv-adjusted) < abs(tv-ideal)
                            and 100*abs(tv-adjusted) <= 15*tv)
            if details:
                print("N", n, "width", eps, "best", winners, top, "first prime", p,
                      "TV", tv, "arc", gap, "ideal", ideal, "adjusted", adjusted)
    assert not saved


def moments(p, d, c, skip):
    xs = range(skip, p)
    size = len(xs)
    critical = [x for x in xs if ((2*x if d == 2 else 3*x*x)+c) % p == 0]
    pairs = size
    for x in xs:
        for y in range(skip, x):
            slope = x+y if d == 2 else x*x+x*y+y*y
            if (slope+c) % p == 0:
                pairs += 2
    first = Q(p*pairs-size*size, (p-1)*size**2)
    second = Q(0)
    for x in critical:
        for y in critical:
            gap = x**d-y**d+c*(x-y)
            if gap % p**2 == 0:
                second += 1
            elif gap % p == 0:
                second -= Q(1, p-1)
    second /= size*size
    assert 0 <= first <= 1 and 0 <= second <= 1
    assert second == Q(len(critical), size*size)
    if not skip and d == 2:
        assert first == Q(1, p)
    if not skip and d == 3 and c == 0:
        roots = sum(x**3 % p == 1 for x in xs)
        assert roots == (3 if p % 3 == 1 else 1)
        assert first == Q(roots-1, p)
    return len(critical), first, second


def powers(tests, details):
    saved = table("powers.csv", "prime exponent degree c residues count roots mean_square", 5)
    all_ok = True
    reversals = []
    for p in (5, 7, 11, 13, 17, 19):
        for skip, label in enumerate(("all", "units")):
            for d in (2, 3):
                left = right = Q(0)
                valid = True
                for c in range(p):
                    roots, one, two = moments(p, d, c, skip)
                    for j, value in enumerate((one, two), 1):
                        key = tuple(map(str, (p, j, d, c, label)))
                        expected = ((p-skip)*p**(j-1), roots, value)
                        ok = saved.pop(key) == tuple(map(str, expected))
                        tests.score(key, "complete mean", ok, True)
                        valid &= ok
                    if one == 0 < two:
                        reversals.append((p, d, c, label))
                    left, right = max(left, one), max(right, two)
                all_ok &= valid
                if d == 3:
                    tests.score((p, label), "cubic maxima", valid, 2*right < left)
                    if details:
                        print("Cubic", p, label, "maxima", left, right)
    assert not saved
    tests.score("all powers", "zero to positive", all_ok, bool(reversals))
    if details:
        print("Zero to positive", reversals)


def check(details):
    tests = Tests()
    angles(tests, details)
    powers(tests, details)
    print("334 checked 240 angular distributions and 576 complete moments.")
    print("Hits", tests.passed)
    print("Misses", len(tests.missed), tests.missed)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
