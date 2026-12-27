"""362. Compare grid overlaps and integrate noisy densities on circular arcs."""
import argparse
import csv
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    items = []
    for n in range(start, 2*start):
        if any(n % d == 0 for d in range(2, z+1)):
            continue
        composite = any(n % d == 0 for d in range(z+1, isqrt(n)+1))
        items.append((n-start, int(composite)))
    composites = sum(label for _, label in items)
    primes = len(items)-composites
    assert items[0][0] > 0 and min(primes, composites) > 0
    return z, primes, composites, items


def aligned(items, m, primes, composites):
    bins = [[0, 0] for _ in range(m)]
    for d, label in items:
        bins[d % m][label] += 1
    lost = sum(min(u*composites, v*primes) for u, v in bins)
    return 1-F(lost, 2*primes*composites)


def right_order(items, r, s):
    # Immediately to the right of r/s the change times decrease at
    # speed d. Those at zero wrap back to just below one.
    return sorted(((-d*r) % s or s, -d, d*r//s, label) for d, label in items)


def grid_loss(order, m, j, scale):
    masses = [0]*m, [0]*m
    moves = []
    for _, minus_d, base, label in order:
        index = (base-minus_d*j) % m
        masses[label][index] += scale[label]
        moves.append((index, label))
    lost = sum(map(min, *masses))
    best = lost
    for i, label in moves:
        k = i+1 if i+1 < m else 0
        same, other = masses[label], masses[1-label]
        lost -= min(same[i], other[i])+min(same[k], other[k])
        same[i] -= scale[label]
        same[k] += scale[label]
        lost += min(same[i], other[i])+min(same[k], other[k])
        if lost < best:
            best = lost
    assert lost == sum(map(min, *masses))
    return best


def noise_loss(items, m, j, r, s, scale):
    # In units of 1/(Ms) the uniform intervals have width s.
    # A common translation puts each center at its interval start.
    period = m*s
    slope = j*s+r
    events = []
    active = [0, 0]
    for d, label in items:
        begin = d*slope % period
        end = (begin+s) % period
        mass = scale[label]
        events.append((begin, label, mass))
        events.append((end, label, -mass))
        if end < begin:
            active[label] += mass
    initial = tuple(active)
    last = total = 0
    for point, label, change in sorted(events):
        if point > last:
            total += (point-last)*min(active)
            last = point
        active[label] += change
    assert tuple(active) == initial
    return total+(period-last)*min(active)


class Minimum:
    def __init__(self):
        self.value = None
        self.winners = self.count = 0

    def update(self, lost, width):
        self.count += 1
        value = F(lost, width)
        if self.value is None or value < self.value:
            self.value = value
            self.winners = 1
        elif value == self.value:
            self.winners += 1

    def valid(self):
        return 1 <= self.winners <= self.count


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, key, name, agrees, passed):
        if not agrees:
            self.open.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.misses.append((key, name))


def load(name, columns):
    with (BASE/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == columns.split()
        rows = list(table)
    assert len(rows) == 8
    return iter(rows)


def measure(start, grids, noises, tests, details):
    z, primes, composites, items = classroom(start)
    scale = composites, primes
    results = {m: (Minimum(), Minimum()) for m in (2, 4, 8, 11)}
    base = {}
    # Every reduced fraction in [0,1) starts exactly one open piece.
    for s in range(1, start):
        for r in range(s):
            if gcd(r, s) != 1:
                continue
            order = right_order(items, r, s)
            for m, (grid, noise) in results.items():
                for j in range(m):
                    grid.update(grid_loss(order, m, j, scale), 1)
                    total = noise_loss(items, m, j, r, s, scale)
                    noise.update(total, s)
                    if r == 0 and j == 1:
                        base[m] = 1-F(total, 2*primes*composites*s)

    previous = None
    for m, (grid, noise) in results.items():
        key = start, m
        fixed = aligned(items, m, primes, composites)
        best = 1-grid.value/(2*primes*composites)
        noisy = 1-noise.value/(2*primes*composites)
        row = (start, z, m, primes, composites, grid.count, fixed, best, grid.winners)
        grid_ok = next(grids) == list(map(str, row))
        row = (start, m, noise.count, base[m], noisy, noise.winners)
        noise_ok = next(noises) == list(map(str, row))
        ok = grid_ok and noise_ok
        tests.record(key, "grid fields", grid_ok, True)
        tests.record(key, "noise fields", noise_ok, True)
        tests.record(key, "aligned scores", ok, fixed == base[m])
        tests.record(key, "positions", ok, grid.count == noise.count > 0)
        tests.record(key, "maximizing counts", ok, grid.valid() and noise.valid())
        tests.record(key, "score order", ok, F(1, 2) <= fixed <= noisy <= best <= 1)
        values = fixed, noisy, best
        if m in (4, 8):
            before, matched = previous
            for name, earlier, later in zip(("aligned", "noise", "grid"), before, values):
                tests.record(key, name+" nondecreasing", ok and matched, later >= earlier)
            tests.record(key, "grid beats noise", ok, best > noisy)
            tests.record(key, "grid beats aligned", ok, best > fixed)
            tests.record(key, "noise beats aligned", ok, noisy > fixed)
        previous = values, ok
        if details:
            print("N", start, "M", m, "positions", grid.count, "aligned", fixed,
                  "noise", noisy, "grid", best, "winners", noise.winners, grid.winners)


def check(details):
    grids = load("grid.csv", "N z M primes composites pieces aligned grid winners")
    noises = load("noise.csv", "N M vertices aligned noise winners")
    tests = Tests()
    for start in (128, 256):
        measure(start, grids, noises, tests, details)
    assert next(grids, None) is None and next(noises, None) is None
    assert tests.hits+len(tests.misses)+len(tests.open) == 72
    print("362 checked 8 optimal grids and 8 optimal noisy readings.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
