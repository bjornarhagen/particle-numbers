"""352. Direct counts, circular interval sums from extrema, and overlaps."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


class Tests:
    def __init__(self):
        self.hits = 0
        self.missed = []
        self.open = []

    def record(self, key, name, agrees, passed):
        if not agrees:
            self.open.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.missed.append((key, name))


def read(name, names, count):
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == names.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def direct(k, r, m):
    hist = {q: ([0]*q, [0]*q) for q in range(2, 32)}
    n = k**r
    i = k
    pairs = correct = used = 0
    while i**r+1 < 2*n:
        x = i**r
        pairs += 1
        correct += (x % 4 == 0)+((x+1) % 4 != 0)
        if x+m < 2*n:
            assert n <= x < x+m < (i+1)**r
            used += 1
            for q, (a, b) in hist.items():
                a[x % q] += 1
                b[(x+m) % q] += 1
        i += 1
    for h, offset in ((pairs, 1), (used, m)):
        assert (k+h-1)**r+offset < 2*n <= (k+h)**r+offset
    return hist, used, pairs, Q(correct, 2*pairs)


def scores(first, second):
    n = sum(first)
    assert n == sum(second)
    # Largest absolute sum on a line also covers wrapped arcs by complement.
    level = low = high = gap = shared = 0
    for a, b in zip(first, second):
        shared += min(a, b)
        level += a-b
        gap = max(gap, level-low, high-level)
        low, high = min(low, level), max(high, level)
    assert level == 0
    return Q(1, 2)+Q(gap, 2*n), 1-Q(shared, 2*n)


def complete(q, r, m):
    base, other = [0]*q, [0]*q
    for j in range(q):
        mark = pow(j, r, q)
        base[mark] += 1
        other[(mark+m) % q] += 1
    return scores(base, other)


def compare(k, r, table, summaries, tests, details):
    b = 1
    while factorial(b+1) <= isqrt(k):
        b += 1
    m = factorial(b)
    assert m*m <= k < factorial(b+1)**2
    hist, h, pairs, quarter = direct(k, r, m)
    actual = {}
    agreed = True
    for q, cells in hist.items():
        key = k, r, q
        arc, free = actual[q] = scores(*cells)
        full_arc, full_free = complete(q, r, m)
        values = arc, free, full_arc, full_free
        ok = next(table) == list(map(str, (*key, *values)))
        agreed &= ok
        tests.record(key, "position fields", ok, True)
        tests.record(key, "actual range", ok, Q(1, 2) <= arc <= free <= 1)
        tests.record(key, "period range", ok, Q(1, 2) <= full_arc <= full_free <= 1)
        if m % q == 0:
            tests.record(key, "coincident marks", ok, all(2*x == 1 for x in values))
        t = h % q
        bound = Q(t*(q-t), q*h)
        tests.record(key, "arc error", ok, abs(arc-full_arc) <= bound)
        tests.record(key, "free error", ok, abs(free-full_free) <= bound)

    key = k, r
    first = min(q for q in actual if m % q != 0)
    arc, free = map(max, zip(*actual.values()))
    aqs = [q for q, row in actual.items() if row[0] == arc]
    fqs = [q for q, row in actual.items() if row[1] == free]
    row = (k, r, k**r, b, m, h, first, actual[first][0], min(aqs), arc,
           min(fqs), free, pairs, quarter)
    ok = next(summaries) == list(map(str, row))
    tests.record(key, "summary fields", ok, True)
    target = Q(5, 8) if r % 2 else Q(3, 4)
    tests.record(key, "neighbor", ok, abs(quarter-target) <= Q(1, pairs))
    tests.record(key, "two thirds", ok and agreed, 3*(2*arc-1) >= 2*(2*free-1))
    tests.record(key, "first position", ok and agreed, first in aqs)
    if details:
        print("K", k, "r", r, "M", m, "pairs", h, "neighbor", f"{float(quarter):.6%}",
              "first", first, f"{float(actual[first][0]):.6%}", "arc", aqs,
              f"{float(arc):.6%}", "free", fqs, f"{float(free):.6%}")


def check(details):
    table = read("positions.csv", "K r q arc free period_arc period_free", 360)
    summaries = read("best.csv",
                     "K r N b M H first_q first_arc arc_q arc free_q free neighbors quarter", 12)
    tests = Tests()
    for k in (256, 4096, 65536, 1048576):
        for r in (2, 3, 4):
            compare(k, r, table, summaries, tests, details)
    assert next(table, None) is None and next(summaries, None) is None
    print("352 checked 360 launch positions and 12 summaries.")
    print("Hits", tests.hits)
    print("Misses", len(tests.missed), tests.missed)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve disagreements before interpreting the affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
