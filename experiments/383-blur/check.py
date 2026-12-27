"""383. Check limits by integrated polynomials and scores by exponential bounds."""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12
HALF = F(1, 2)


def pack(low, high):
    def pair(x):
        return floor(x*UNIT), ceil(x*UNIT)

    assert low <= high
    return pair(low) if pair(low) == pair(high) else None


def root(x2, bits):
    scale = 1 << bits
    target = x2*scale**2
    lo, hi = 0, 2*scale+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**2 <= target:
            lo = mid
        else:
            hi = mid
    assert lo**2 <= target < hi**2
    return F(lo, scale), F(lo if lo**2 == target else hi, scale)


def polynomial(x2, a, d, k):
    # Divide the integrated geometric polynomial by its upper endpoint.
    total = 0
    ratio = d*x2/a
    assert 0 <= ratio <= F(3, 4)
    for j in reversed(range(k)):
        total = F(1, 2*j+1)+total*ratio
    return total/a


def integral(a, cap, d):
    constant = min(a-d, cap)
    if constant <= HALF:
        return (HALF, HALF)
    if d == 0 or a-4*d >= cap:
        score = 1-F(1, 4)/constant
        return score, score
    x2 = max(F(1), (a-cap)/d)
    y2 = min(F(4), (a-HALF)/d)
    assert x2 < y2
    bits = 160
    while True:
        x, X = root(x2, bits)
        y, Y = root(y2, bits)
        k = 3*bits
        left = polynomial(x2, a, d, k)
        right = polynomial(y2, a, d, k)
        low = y*right-X*left
        high = Y*right-x*left+2*(Y-x)*(1-HALF/a)**k
        # The integral of the error on the capped, varying and flat pieces.
        error_min = (x-1)/(4*cap)+low/4+(2-Y)/2
        error_max = (X-1)/(4*cap)+high/4+(2-y)/2
        bounds = 1-error_max, 1-error_min
        if pack(*bounds):
            return bounds
        bits *= 2


def classroom(start):
    z = 0
    while 2**((z+1)**2) <= start**10:
        z += 1
    grids = []
    candidate = z
    while len(grids) < 8:
        candidate += 1
        if all(candidate % j for j in range(2, isqrt(candidate)+1)):
            grids.append(candidate)
    assert grids[-1] < start
    weights = []
    for q in grids:
        denom = 1
        while denom < q:
            denom *= 2
        weights.append(F(1, denom))
    total = sum(weights)
    p = 0
    composites = []
    for n in range(start, 2*start):
        if any(n % i == 0 for i in range(2, z+1)):
            continue
        if all(n % i for i in range(z+1, isqrt(n)+1)):
            p += 1
        else:
            hits = [int(n % q == 0) for q in grids]
            composite = (n, F(sum(hits[:4]), 4), F(sum(hits[4:]), 4),
                         F(sum(hits), 8), sum(w*x for w, x in zip(weights, hits))/total)
            composites.append(composite)

    def sites(sizes):
        return len({F(j, q) for q in sizes for j in range(q)})

    all_sites = sites(grids)
    first = sites(grids[:4])
    costs = (first, all_sites, all_sites*2, first+sites(grids[4:]), all_sites)
    return (start, z, p, len(composites)), costs, composites


def log_two(bits):
    x = F(1, 3)
    partial = sum(2*x**j/j for j in range(1, 2*bits, 2))
    upper = partial+2*x**(2*bits+1)/((2*bits+1)*(1-x*x))
    return floor(partial*(1 << bits)), ceil(upper*(1 << bits))


def exponential(negative_arg, logs, bits):
    # Evaluate exp(-arg/8), then square the bracket three times.
    scale = 1 << bits
    lo = floor(negative_arg*logs[0]/8)
    hi = ceil(negative_arg*logs[1]/8)
    assert 0 <= lo <= hi <= scale
    small = large = scale
    low = high = scale
    for j in range(1, bits//4+2):
        denom = j*scale
        small = small*lo//denom
        large = (large*hi+denom-1)//denom
        if j == bits//4+1:
            assert j % 2 == 1
            low -= large
        elif j % 2:
            low -= large
            high -= small
        else:
            low += small
            high += large
    assert low > 0
    for _ in range(3):
        low = low*low//scale
        high = (high*high+scale-1)//scale
    return F(low, scale), F(high, scale)


def overlap(signal):
    eta = F(1, 8)
    return 4*max(0, min(eta, signal+eta)-max(-eta, signal-eta))


def readings(start, b, data):
    bits = 160
    while True:
        logs = log_two(bits)
        losses = [[F(0)]*5 for _ in range(2)]
        for n, first, second, combined, weighted in data:
            if not combined or not b:
                factors = (1, 1)
            else:
                factors = exponential(b*F(n*n, start*start), logs, bits)
            for row, factor in zip(losses, factors):
                f = overlap(first*factor)
                s = overlap(second*factor)
                c = overlap(combined*factor)
                w = overlap(weighted*factor)
                for i, value in enumerate((f, c, c*c, f*s, w)):
                    row[i] += value
        result = [(1-hi/(2*len(data)), 1-lo/(2*len(data))) for hi, lo in zip(*losses)]
        if all(pack(*pair) for pair in result):
            return result
        bits *= 2


def load(name, header, count):
    with (BASE/name).open(newline="") as stream:
        data = list(csv.reader(stream))
    assert len(data) == count+1 and data[0] == header.split()
    return iter(data[1:])


def check(details):
    hits = 0
    misses, unresolved = [], []

    def test(case, name, value, forecast=False):
        nonlocal hits
        if value:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    def compare(table, case, expected):
        test(case, "all fields", next(table) == list(map(str, expected)))
        if details:
            print(*expected)

    def greater(case, name, x, y):
        if x[0] > y[1]:
            test(case, name, True)
        elif x[1] <= y[0]:
            test(case, name, False, True)
        else:
            unresolved.append((case, name))

    limits = load("limits.csv", "menu D A M lower upper", 42)
    finite = load("readings.csv", "N z primes composites b first_sites first_lo first_hi "
                  "all_sites all_lo all_hi repeat_sites repeat_lo repeat_hi "
                  "split_sites split_lo split_hi dyadic_sites dyadic_lo dyadic_hi", 30)
    values = {}
    for menu, (a, m) in enumerate(((1, -1), (1, -1), (1, F(3, 4)),
                                   (1, F(3, 4)), (2, -1), (2, F(3, 2))), 1):
        prior = None
        for numerator in (0, 1, 2, 4, 8, 16, 32):
            d = F(numerator, 16)
            case = menu, d
            cap = a if m == -1 else m
            bound = integral(a, cap, d)
            values[case] = bound
            compare(limits, case, (*case, a, m, *pack(*bound)))
            test(case, "score range", HALF <= bound[0] <= bound[1] <= 1)
            if prior is None:
                control = (F(3, 4), F(3, 4), F(2, 3), F(2, 3), F(7, 8), F(5, 6))[menu-1]
                test(case, "380 limit", bound == (control, control))
            else:
                test(case, "nonincreasing", prior[0] >= bound[1])
            prior = bound
            if menu in (2, 4):
                test(case, "same effective cap", bound == values[menu-1, d])
    target = (F(2, 3),)*2
    greater(1, "below two thirds at 1/8", target, values[1, F(1, 8)])
    # For D=1/4 the varying term never exceeds 3/4, so this is exact.
    test(3, "same limit at 1/4", values[1, F(1, 4)] == values[3, F(1, 4)], True)
    greater(5, "above two thirds at 1/2", values[5, HALF], target)

    controls = {128: (1, F(27, 28), F(55, 56), 1),
                256: (1, F(14, 15), F(29, 30), 1),
                1024: (F(159, 194), F(145, 194), F(167, 194), F(189, 194)),
                8192: (F(593, 830), F(2231, 3320), F(983, 1328), F(671, 830)),
                65536: (F(5405, 7911), F(5140, 7911), F(3713, 5274), F(5999, 7911))}
    for start, zero in controls.items():
        counts, costs, data = classroom(start)
        prior = None
        for b in (F(0), F(1, 8), F(1, 4), HALF, F(1), F(2)):
            case = start, b
            current = readings(start, b, data)
            row = [*counts, b]
            for cost, pair in zip(costs, current):
                row.extend((cost, *pack(*pair)))
            compare(finite, case, row)
            test(case, "score ranges", all(HALF <= lo <= hi <= 1 for lo, hi in current))
            if prior is None:
                test(case, "380 scores", current[:4] == [(x, x) for x in zero])
            else:
                test(case, "nonincreasing", all(old[0] >= new[1]
                     for old, new in zip(prior, current)))
            prior = current
            first, full, repeat, split, dyadic = current
            test(case, "split at least repeat", split[0] >= repeat[1])
            test(case, "repeat at least full", repeat[0] >= full[1])
            greater(case, "split wins", split, repeat)
            if b in (HALF, 1):
                greater(case, "dyadic beats full", dyadic, full)
                greater(case, "first four beat dyadic", first, dyadic)
            if b == 2:
                for i, value in enumerate(current, 1):
                    greater((*case, i), "below three fifths", (F(3, 5),)*2, value)
    print("383 checked 42 limiting scores and 30 sets of five finite scores.")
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
