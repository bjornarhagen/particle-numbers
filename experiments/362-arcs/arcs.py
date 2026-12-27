"""362. Maximize over grid rotations or integrate over them for noisy angles."""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def classroom(start):
    z = isqrt(10*(start.bit_length()-1))
    end = 2*start
    prime = bytearray([1])*end
    allowed = bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for i in range(p*p, end, p):
                prime[i] = 0
            if p <= z:
                for i in range(p, end, p):
                    allowed[i] = 0
    assert z <= isqrt(end-1) and not allowed[start]
    offsets = [d for d in range(start) if allowed[start+d]]
    pos = sum(prime[start+d] for d in offsets)
    neg = len(offsets)-pos
    weights = [(d, neg if prime[start+d] else -pos) for d in offsets]
    assert pos > 0 and neg > 0 and sum(w for d, w in weights) == 0
    return z, pos, neg, weights


def pieces(order):
    a, b, c, d = 0, 1, 1, order
    while a < b:
        assert b*c-a*d == 1 and max(b, d) <= order < b+d
        yield a, b, a+c, b+d
        k = (order+b)//d
        a, b, c, d = c, d, k*c-a, k*d-b
    assert a == b == 1


def changes(weights, r, s):
    # Bin at t=0 before applying the integer part j. Each entry moves
    # one bin forward at its change point, measured in units of 1/s.
    events = []
    for d, weight in weights:
        base, remainder = divmod(d*r, s)
        events.append((s-remainder, d, base, weight))
    return sorted(events)


def sweep(events, m, j, s):
    bins = [0]*m
    moves = []
    for end, d, base, weight in events:
        index = (base+d*j) % m
        bins[index] += weight
        moves.append((end, index, weight))
    total = sum(map(abs, bins))
    peak = area = last = 0
    for end, index, weight in moves:
        # Read only at positive interval lengths. All moves at one
        # endpoint take effect together before the next reading.
        if end > last:
            area += (end-last)*total
            if total > peak:
                peak = total
            last = end
        other = (index+1) % m
        total -= abs(bins[index])+abs(bins[other])
        bins[index] -= weight
        bins[other] += weight
        total += abs(bins[index])+abs(bins[other])
    if last < s:
        area += (s-last)*total
        peak = max(peak, total)
    return peak, area


class Peak:
    def __init__(self):
        self.num, self.den = -1, 1
        self.count = self.ties = 0

    def add(self, num, den):
        self.count += 1
        gap = num*self.den-self.num*den
        if gap > 0:
            self.num, self.den = num, den
            self.ties = 1
        elif gap == 0:
            self.ties += 1

    def score(self, scale):
        return Fraction(1, 2)+Fraction(self.num, self.den*scale)


def measure(start, grids, noise):
    z, pos, neg, weights = classroom(start)
    scale = 4*pos*neg
    results = {m: (Peak(), Peak()) for m in (2, 4, 8, 11)}
    aligned = {}
    for a, b, mid, den in pieces(start-1):
        vertex = changes(weights, a, b)
        inside = changes(weights, mid, den)
        for m, (grid, noisy) in results.items():
            for j in range(m):
                peak, _ = sweep(inside, m, j, den)
                grid.add(peak, 1)
                _, area = sweep(vertex, m, j, b)
                noisy.add(area, b)
                if a == 0 and j == 1:
                    aligned[m] = Fraction(1, 2)+Fraction(area, b*scale)
    for m, (grid, noisy) in results.items():
        bins = [0]*m
        for d, w in weights:
            bins[d % m] += w
        fixed = Fraction(1, 2)+Fraction(sum(map(abs, bins)), scale)
        assert fixed == aligned[m] and grid.count == noisy.count
        grids.append((start, z, m, pos, neg, grid.count, fixed, grid.score(scale), grid.ties))
        noise.append((start, m, noisy.count, aligned[m], noisy.score(scale), noisy.ties))


def save(name, columns, rows):
    assert len(rows) == 8
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


def run():
    grids, noise = [], []
    for start in (128, 256):
        measure(start, grids, noise)
    save("grid.csv", "N z M primes composites pieces aligned grid winners", grids)
    save("noise.csv", "N M vertices aligned noise winners", noise)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
