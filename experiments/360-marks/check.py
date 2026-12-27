"""360. Check overlaps of classroom labels and enclose the ideal lamp scores."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, key, name, agrees, passed):
        if not agrees or passed is None:
            self.open.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((key, name))


def load(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def passes(n, trials):
    for d in trials:
        if d*d > n:
            break
        if n % d == 0:
            return False
    return True


def classroom_primes(limit):
    primes = [2]
    for n in range(3, limit+1, 2):
        if passes(n, primes):
            primes.append(n)
    return primes


class Tally:
    def __init__(self, start, steps):
        self.start = start
        self.steps = steps
        self.q = 1
        for p in steps:
            self.q *= p
        self.blocks = [[0, 0] for _ in range(min(start, self.q))]
        self.marks = [[0, 0] for _ in range(self.q)]
        self.lit = [0, 0]

    def signal(self, n):
        return any(n % p == 0 for p in self.steps)

    def add(self, n, label):
        # Largest i with floor(i N/B) <= n-N.
        index = ((n-self.start+1)*len(self.blocks)-1)//self.start
        self.blocks[index][label] += 1
        self.marks[n % self.q][label] += 1
        if self.signal(n):
            self.lit[label] += 1

    def verify(self, z, totals, equality, rows, tests, details):
        primes, composites = totals
        start, q, j = self.start, self.q, len(self.steps)
        key = start, j

        def best(cells):
            assert list(map(sum, zip(*cells))) == totals
            overlap = sum(min(a*composites, b*primes) for a, b in cells)
            return 1-F(overlap, 2*primes*composites)

        block, mark = best(self.blocks), best(self.marks)
        wrong, hits = self.lit
        lamp = (F(primes-wrong, primes)+F(hits, composites))/2
        lights = sum(self.signal(i) for i in range(q))
        period = F(q+lights, 2*q)
        adjusted = F(q*composites+lights*(primes+composites), 2*q*composites)
        bits = 0
        while 2**bits < q:
            bits += 1
        row = (start, z, j, q, bits, *totals, hits, block, lamp, mark, period, adjusted)
        ok = next(rows) == list(map(str, row))
        tests.record(key, "reading fields", ok, True)
        tests.record(key, "no lit prime", ok, wrong == 0)
        tests.record(key, "lamp identity", ok, lamp == F(composites+hits, 2*composites))
        tests.record(key, "score ranges", ok, all(F(1, 2) <= x <= 1 for x in (block, lamp, mark)))
        tests.record(key, "mark at least lamp", ok, mark >= lamp)
        if q >= start:
            tests.record(key, "perfect indices", ok, mark == block == 1)
        if j == 1:
            tests.record(key, "equality in 350", ok, lamp == equality)
        if start >= 65536:
            tests.record(key, "lamp beats blocks", ok, lamp > block)
            tests.record(key, "closer after removal", ok, abs(adjusted-lamp) < abs(period-lamp))
            if j == 3:
                tests.record(key, "mark beats lamp", ok, mark > lamp)
        if details:
            print("N", start, "j", j, "lit", hits, "of", composites,
                  "block", block, "lamp", lamp, "mark", mark,
                  "period", period, "adjusted", adjusted)


def readings(primes, rows, tests, details):
    known = [(1024, F(59, 97)), (8192, F(48, 83)),
             (65536, F(1493, 2637)), (524288, F(33923, 61928))]
    for start, equality in known:
        z = 0
        while 2**((z+1)**2) <= start**10:
            z += 1
        small = [p for p in primes if p <= z]
        trial = [p for p in primes if z < p and p*p < 2*start]
        tallies = [Tally(start, trial[:j]) for j in (1, 2, 3)]
        totals = [0, 0]
        for n in range(start, 2*start):
            if any(n % p == 0 for p in small):
                continue
            label = int(not passes(n, trial))
            totals[label] += 1
            for tally in tallies:
                tally.add(n, label)
        for tally in tallies:
            tally.verify(z, totals, equality, rows, tests, details)


def enclose(steps):
    unit = 1 << 128
    lower = upper = unit
    small = large = unit
    exponent = 0
    for p in steps:
        # Outward bounds in units of 2^-128 on the unlit fraction.
        lower = lower*(p-1)//p
        upper = (upper*(p-1)+p-1)//p

        # Invariant for the running product Q of spacings
        # small * 2^exponent <= unit * Q <= large * 2^exponent.
        small *= p
        large *= p
        shift = small.bit_length()-unit.bit_length()
        small >>= shift
        large = ((large-1) >> shift)+1
        exponent += shift
    bits = exponent+1 if unit < small <= large <= 2*unit else None
    assert 0 < lower <= upper < unit
    return bits, (1-F(upper, 2*unit), 1-F(lower, 2*unit))


def less(a, b):
    if a[1] < b[0]:
        return True
    if a[0] >= b[1]:
        return False
    return None


def ideal(primes, rows, tests, details):
    previous = {}
    for j in range(2, 11, 2):
        z = 2**j
        first = None
        for end, limit in ((2**(3*j//2), F(2, 3)), (2**(2*j), F(3, 4))):
            key = j, end
            steps = [p for p in primes if z < p <= end]
            bits, score = enclose(steps)
            low, high = ((x*10**9+F(1, 2))//1 for x in score)
            row = (j, z, end, len(steps), bits, low, limit)
            ok = next(rows) == list(map(str, row)) and bits is not None and low == high
            tests.record(key, "ideal fields", ok, True)
            tests.record(key, "fewer tests than bits", ok, bits is not None and len(steps) < bits)
            if first is not None:
                earlier, agreed = first
                tests.record(key, "higher cutoff helps", ok and agreed, less(earlier, score))
            first = score, ok

            lo, hi = score
            error = max(0, lo-limit, limit-hi), max(limit-lo, hi-limit)
            if limit in previous:
                earlier, agreed = previous[limit]
                tests.record(key, "error decreases", ok and agreed, less(error, earlier))
            previous[limit] = error, ok
            if j >= 8:
                tests.record(key, "error below 0.001", ok, less(error, (F(1, 1000),)*2))
            if details:
                print("Z", z, "Y", end, "primes", len(steps), "bits", bits,
                      "billionths", low if low == high else "unresolved", "limit", limit)


def check(details):
    tests = Tests()
    finite = load("readings.csv", "N z j Q bits primes composites lit block lamp mark period adjusted", 12)
    periods = load("ideal.csv", "j Z Y primes bits billionths limit", 10)
    primes = classroom_primes(1024**2)
    readings(primes, finite, tests, details)
    ideal(primes, periods, tests, details)
    assert next(finite, None) is None and next(periods, None) is None
    assert tests.hits+len(tests.misses)+len(tests.open) == 116
    print("360 checked 12 block and mark comparisons and 10 complete periods.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve disagreements or inconclusive bounds before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
