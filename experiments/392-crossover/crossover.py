"""Bound the period split, growth-rate difference and two-dip launch thresholds."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
K_LO = F(151566170, 2**30)
K_HI = F(151566898, 2**30)
SPLIT = 10**13
RATE = 10**21
CLOCK = 10**9


class Bounds:
    """Closed rational intervals. Products and ratios here have positive inputs."""

    def __init__(self, low, high=None):
        self.lo = F(low)
        self.hi = self.lo if high is None else F(high)
        assert self.lo <= self.hi

    def __add__(self, other):
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bounds(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        assert min(self.lo, other.lo) > 0
        return Bounds(self.lo * other.lo, self.hi * other.hi)

    def __truediv__(self, other):
        assert min(self.lo, other.lo) > 0
        return Bounds(self.lo / other.hi, self.hi / other.lo)

    def square(self):
        return self * self

    def root(self, scale=10**30):
        assert self.lo > 0
        x = self.lo * scale**2
        y = self.hi * scale**2
        low = isqrt(floor(x))
        high = isqrt(floor(y))
        return Bounds(F(low, scale), F(high + (high**2 < y), scale))

    def grid(self, scale):
        return floor(scale * self.lo), ceil(scale * self.hi)


ONE, TWO, FOUR = map(Bounds, (1, 2, 4))


def period_sign(k, digit):
    """Compare the arithmetic-geometric mean squared with 1/32."""
    delta = F(digit, SPLIT)
    steps, precision = 16, 36
    while True:
        grid = 10**precision
        x = Bounds(delta).root(grid)
        y = Bounds(1 - 3*k*k + delta/2).root(grid)
        for _ in range(steps):
            x, y = (x*y).root(grid), (x+y)/TWO
            if 32*x.lo**2 > 1:
                return 1
            if 32*y.hi**2 < 1:
                return -1
        steps *= 2
        precision *= 2


def bracket(k):
    lo, hi = SPLIT//10**7, SPLIT//10**6
    assert period_sign(k, lo) < 0 < period_sign(k, hi)
    while hi - lo > 1:
        mid = (lo+hi)//2
        if period_sign(k, mid) > 0:
            hi = mid
        else:
            lo = mid
    assert period_sign(k, lo) < 0 < period_sign(k, hi)
    return lo, hi


def from_grid(pair, scale):
    return Bounds(F(pair[0], scale), F(pair[1], scale))


def eigenvalues(split):
    k2 = Bounds(K_LO, K_HI).square()
    delta = from_grid(split, SPLIT)
    a = TWO*k2
    b = ONE - k2 - delta/TWO
    c = ONE - k2 + delta/TWO
    assert 0 < a.lo and a.hi < b.lo and delta.lo > 0
    sb = ((b-a).square() + a*b).root()
    sc = ((c-a).square() + a*c).root()
    yc = sb - (a+b)/TWO
    yb = sc - (a+c)/TWO
    gap = delta*((b+c-a)/(sb+sc) - ONE/TWO)
    assert min(yc.lo, yb.lo, gap.lo) > 0
    return yc, yb, gap


def rates(i, split, eigen):
    yc, yb, gap = eigen
    gamma = Bounds(F(2)**i)
    lc = (gamma.square() + FOUR*yc).root()
    lb = (gamma.square() + FOUR*yb).root()
    lam = TWO*yc/(gamma+lc)
    d = TWO*gap/(lc+lb)
    r = d/lam
    assert 0 < r.lo and r.hi < 1
    lam21, d21, r21 = (value.grid(RATE) for value in (lam, d, r))
    lam, r = from_grid(lam21, RATE), from_grid(r21, RATE)
    integral = Bounds(1 - r.hi/2, 1 - r.lo/2 + r.hi**2/3)
    lag = (integral/lam).grid(10**12)
    halvings = (ONE/r).grid(1)
    return i, *split, *lam21, *d21, *r21, *lag, *halvings


def launches(row):
    d = from_grid(row[5:7], RATE)
    r = from_grid(row[7:9], RATE)
    for j in range(1, 11):
        q_minus_one = Bounds(F(j, 2**24))
        h = (q_minus_one/d).grid(CLOCK)
        ratio = (q_minus_one/r).grid(CLOCK)
        code = 1 if ratio[1] < CLOCK else 0 if ratio[0] > CLOCK else -1
        yield row[0], j, *h, *ratio, code


def score(table, tests):
    assert len(table) == 13 and len(tests) == 130
    misses = []
    low, high = table[0][1:3]
    if not (4_800_000 < low <= high < 5_100_000 and 50000*high < 50001*low):
        misses.append("period split")
    previous = None
    winners = []
    for index, row in enumerate(table):
        i = row[0]
        assert i == index-6
        assert all(0 < row[k] <= row[k+1] for k in range(1, 13, 2))
        if previous is not None:
            for k in (3, 5, 11):
                if previous[k] <= row[k+1]:
                    misses.append(("decrease", i, k))
            for k in (7, 9):
                if previous[k+1] >= row[k]:
                    misses.append(("increase", i, k))
        previous = row
        if not 2*10**14 < row[7] <= row[8] < 6*10**14:
            misses.append(("excess", i))
        if i == -1:
            if not 35*10**13 < row[7] <= row[8] < 39*10**13:
                misses.append("excess at damping 1/2")
            if not 2143*10**9 < row[9] <= row[10] < 2145*10**9:
                misses.append("lag at damping 1/2")
            if not 2_600_000 < row[11] <= row[12] < 2_800_000:
                misses.append("halvings at damping 1/2")
        group = tests[10*index:10*index+10]
        codes = [test[-1] for test in group]
        count = codes.count(1)
        if -1 in codes:
            misses.append(("undecided", i))
        if not (0 < count < 10 and codes == [1]*count + [0]*(10-count)):
            misses.append(("initial segment", i))
        if winners and count < winners[-1]:
            misses.append(("count decrease", i))
        winners.append(count)
    for i, expected in ((-6, 4), (-1, 6), (6, 9)):
        if winners[i+6] != expected:
            misses.append(("count", i, winners[i+6]))
    return winners, misses


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    split = bracket(K_LO)[0], bracket(K_HI)[1]
    eigen = eigenvalues(split)
    rows = [rates(i, split, eigen) for i in range(-6, 7)]
    cases = [test for row in rows for test in launches(row)]
    winners, misses = score(rows, cases)
    save("rates.csv", "i delta_lo13 delta_hi13 lambda_lo21 lambda_hi21 gap_lo21 "
         "gap_hi21 r_lo21 r_hi21 lag_lo12 lag_hi12 halves_lo halves_hi", rows)
    save("launches.csv", "i j h_lo9 h_hi9 j_lo9 j_hi9 return", cases)
    print("392 bounds at damping 1/2", rows[5])
    print("launches with a return", winners)
    print("misses", misses)


if __name__ == "__main__":
    main()
