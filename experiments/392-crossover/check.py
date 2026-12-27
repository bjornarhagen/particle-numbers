"""Check the squared means, rate endpoints and every launch by integer comparisons."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID = 10**21


def root(x, upper, digits=30):
    """Find one outward endpoint by bisection on the integer grid."""
    assert x > 0
    scale = 10**digits
    n, d = x.numerator * scale**2, x.denominator
    left, right = 0, 1 << ((n.bit_length()+1)//2)
    while right > left+1:
        m = (left+right)//2
        if d*m*m <= n:
            left = m
        else:
            right = m
    assert d*left**2 <= n < d*right**2
    return F(right if upper and d*left**2 != n else left, scale)


def period(k_digit, delta_digit, above):
    # Bound from below if the common mean should exceed the target.
    k, delta = F(k_digit, 2**30), F(delta_digit, 10**13)
    steps, digits = 16, 36
    while True:
        estimates = []
        for upper in (False, True):
            x, y = delta, 1 - 3*k**2 + delta/2
            assert 0 < x < y
            for _ in range(steps):
                geometric = root(x*y, upper, digits)
                x, y = geometric, (x+y+2*geometric)/4
            estimates.append((x, y))
        low, high = estimates[0][0], estimates[1][1]
        assert low <= high
        if low > F(1, 32) or high < F(1, 32):
            assert (low > F(1, 32)) == above
            return
        steps *= 2
        digits *= 2


def spectrum(delta_lo, delta_hi):
    assert 10**6 <= delta_lo < delta_hi <= 10**7
    period(151566170, delta_lo, False)
    period(151566170, delta_lo+1, True)
    period(151566898, delta_hi-1, False)
    period(151566898, delta_hi, True)
    dlo, dhi = F(delta_lo, 10**13), F(delta_hi, 10**13)
    klo, khi = (F(k, 2**30)**2 for k in (151566170, 151566898))
    a = 2*klo, 2*khi
    b = 1-khi-dhi/2, 1-klo-dlo/2
    c = 1-khi+dlo/2, 1-klo+dhi/2
    assert a[1] < b[0] and a[1] < c[0]
    def radicals(x):
        return [root((x[s]-a[1-s])**2 + a[s]*x[s], s) for s in (0, 1)]

    sb, sc = radicals(b), radicals(c)
    yc = [sb[s]-(a[1-s]+b[1-s])/2 for s in (0, 1)]
    yb = [sc[s]-(a[1-s]+c[1-s])/2 for s in (0, 1)]
    diff = [(dlo, dhi)[s]*((b[s]+c[s]-a[1-s])/(sc[1-s]+sb[1-s]) - F(1, 2))
            for s in (0, 1)]
    assert all(0 < x[0] < x[1] for x in (yc, yb, diff))
    return yc, yb, diff


def check_adjacent(pair, endpoints, scale):
    lo, hi = pair
    left, right = endpoints
    assert 0 < lo <= hi and 0 < left <= right
    assert lo <= left*scale < lo+1
    assert hi-1 < right*scale <= hi


def verify_rate(row, yc, yb, diff):
    gamma = F(2)**row[0]
    lc = [root(4*yc[s]+gamma**2, s) for s in (0, 1)]
    lb = [root(4*yb[s]+gamma**2, s) for s in (0, 1)]
    lam = [2*yc[s]/(gamma+lc[1-s]) for s in (0, 1)]
    gap = [2*diff[s]/(lc[1-s]+lb[1-s]) for s in (0, 1)]
    excess = [gap[s]/lam[1-s] for s in (0, 1)]
    assert 0 < excess[0] <= excess[1] < 1
    check_adjacent(row[3:5], lam, GRID)
    check_adjacent(row[5:7], gap, GRID)
    check_adjacent(row[7:9], excess, GRID)
    rlo, rhi = F(row[7], GRID), F(row[8], GRID)
    lag_low = (2-rhi)*GRID/(2*row[4])
    lag_high = (6-3*rlo+2*rhi**2)*GRID/(6*row[3])
    check_adjacent(row[9:11], (lag_low, lag_high), 10**12)
    check_adjacent(row[11:13], (1/rhi, 1/rlo), 1)


def verify_launches(row, cases, misses):
    n = 10**9
    labels = []
    for j, record in enumerate(cases, 1):
        assert record[:2] == (row[0], j)
        num = j*GRID*n
        for pos, target in ((5, 2), (7, 4)):
            small, large = row[pos]*(2**24), row[pos+1]*(2**24)
            lo, hi = record[target:target+2]
            assert 0 < lo <= hi
            assert lo*large <= num < (lo+1)*large
            assert (hi-1)*small < num <= hi*small
        if num <= (n-1)*row[7]*(2**24):
            label = 1
        elif num >= (n+1)*row[8]*(2**24):
            label = 0
        else:
            label = -1
        assert label == record[-1]
        labels.append(label)
    if min(labels) < 0:
        misses.append(("unresolved", row[0]))
    if labels[0] != 1 or labels[-1] != 0 or labels != sorted(labels, reverse=True):
        misses.append(("ordering", row[0]))
    return labels.count(1)


def read(name, fields, expected):
    with (BASE/name).open(encoding="ascii", newline="") as handle:
        lines = csv.reader(handle)
        assert next(lines) == fields.split()
        rows = [tuple(int(s) for s in line) for line in lines]
    assert len(rows) == expected
    assert all(len(row) == len(fields.split()) for row in rows)
    return rows


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    rates = read("rates.csv", "i delta_lo13 delta_hi13 lambda_lo21 lambda_hi21 gap_lo21 "
                 "gap_hi21 r_lo21 r_hi21 lag_lo12 lag_hi12 halves_lo halves_hi", 13)
    cases = read("launches.csv", "i j h_lo9 h_hi9 j_lo9 j_hi9 return", 130)
    misses = []
    low, high = rates[0][1:3]
    eigen = spectrum(low, high)
    if low <= 48*10**5 or high >= 51*10**5 or F(high, low) >= F(100002, 100000):
        misses.append("period width")
    counts = []
    for index, row in enumerate(rates):
        i = index - 6
        assert row[:3] == (i, low, high)
        verify_rate(row, *eigen)
        block = cases[index*10:(index+1)*10]
        counts.append(verify_launches(row, block, misses))
        if row[7] <= GRID*2//10**7 or row[8] >= GRID*6//10**7:
            misses.append(("all excesses", i))
        if details:
            print("i", i, "gap", row[5:7], "lag", row[9:11], "returns", counts[-1])
    for field, name in ((3, "rate"), (5, "gap"), (7, "excess"), (9, "lag"), (11, "halvings")):
        order = rates if field in (7, 9) else rates[::-1]
        if any(a[field+1] >= b[field] for a, b in zip(order, order[1:])):
            misses.append(("monotonicity", name))
    half = rates[5]
    if half[7] <= GRID*35//10**8 or half[8] >= GRID*39//10**8:
        misses.append("excess at half damping")
    if not F(2143, 1000) < F(half[9], 10**12) <= F(half[10], 10**12) < F(2145, 1000):
        misses.append("lag at half damping")
    if half[11] <= 26*10**5 or half[12] >= 28*10**5:
        misses.append("halvings at half damping")
    if counts != sorted(counts):
        misses.append("nondecreasing counts")
    for index, expected in ((0, 4), (5, 6), (12, 9)):
        if counts[index] != expected:
            misses.append(("count", index-6, counts[index]))
    print("392 checked squared means, 13 damping settings and 130 launches.")
    print("misses", misses)


if __name__ == "__main__":
    main()
