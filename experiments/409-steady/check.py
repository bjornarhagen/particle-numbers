"""409. Replay the deformed lamps and verify both speed certificates."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
COUNTS = range(2, 101)
PRIMES = set(COUNTS)-{i*j for i in COUNTS for j in COUNTS}


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert len(table) == count+1 and table[0] == columns.split()
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def square(poly):
    out = [0]*(2*len(poly)-1)
    for i, x in enumerate(poly):
        for j, y in enumerate(poly):
            out[i+j] += x*y
    return out


def prepare(m):
    mode = [1]+[0]*(m*m)
    for i in range(1, m+1):
        mode[i*i] = 2
    h = square(square(mode))
    scale = sum(h)+24
    h[2] -= 24
    length = (m*m+1)//2
    for j in range(2*length-1):
        term = 16*min(j+1, 2*length-1-j)
        h[2*j+1] -= term
        scale += term
    assert scale == (2*m+1)**4+16*length**2+24
    assert h[0] == 1 and h[-1] == 16
    return h, scale


def solve(h, a):
    j = len(h)-1
    full = [F(0)]*(j+2)
    full[j+1] = -a*h[j]
    period = [h[0]+h[j]]+h[1:j]
    intercept = [F(0)]*(j+2)
    slope = [F(1)]*(j+2)
    for n in range(j, 0, -1):
        full[n] = h[n]+a*(full[n+1]-h[n-1])
        intercept[n] = period[n % j]+a*(intercept[n+1]-period[n-1])
        slope[n] = a*slope[n+1]
    first = intercept[1]/(1-slope[1])
    grid = [c+t*first for c, t in zip(intercept, slope)]
    assert grid[j+1] == grid[1]
    return full, grid


def shapes(rows, test, details):
    h, scale = prepare(10)
    first_miss = [None, None]
    for q in (0, 20, 14, 10, 7, 5):
        a = F(1, 1 << q) if q else F(0)
        signals = solve(h, a)
        if q == 20:
            test(q, "sup error", scale*2*a/(1-a) < 4)
        if q == 5:
            test(q, "one", abs(abs(signals[0][1])-abs(signals[1][1])) > F(1, 4), True)
        for n in range(1, 101):
            prime = int(n in PRIMES)
            stored = next(rows)
            test((q, n), "order", stored[:3] == [str(a), str(n), str(prime)])
            dark = []
            for scan, signal in enumerate(signals):
                value = abs(signal[n])
                test((q, n, scan), "amplitude", value <= scale)
                offset = 3+3*scan
                floor = int(stored[offset])
                assert stored[offset] == str(floor)
                test((q, n, scan), "floor", floor <= value*10**8 < floor+1)
                dark.append(int(value <= 4))
                flags = [str(int(value == 0)), str(dark[-1])]
                test((q, n, scan), "lamps", stored[offset+1:offset+3] == flags)
                if q == 0:
                    test((n, scan), "steady", value == abs(h[n]) and (value == 0) == prime)
                else:
                    test((q, n, scan), "no zeros", bool(value), scan == 1 and q != 20)
                if q in (0, 20):
                    test((q, n, scan), "threshold", dark[-1] == prime)
                if dark[-1] != prime and first_miss[scan] is None:
                    first_miss[scan] = q
            test((q, n), "same decisions", dark[0] == dark[1], True)
            if details:
                print(*stored)
    for scan, miss in enumerate(first_miss):
        test(scan, "first error", miss == 7, True)


def norm_data(h, sampled):
    length = len(h)-1
    coeff = h[:] if not sampled else [h[0]+h[-1]]+h[1:-1]
    out = {}
    for n in range(1, length//4+1):
        terms = F(0)
        for k, b in enumerate(coeff):
            if k != n:
                d = abs(k-n)
                if sampled:
                    d = min(d, length-d)
                terms += F(b, d)**2
        out[n] = terms*F(11, 7)**2 if sampled else terms
    return out


def compare_root(value, threshold):
    """Compare the nonnegative square root with a rational threshold."""
    if threshold < 0:
        return 1
    if value == threshold**2:
        return 0
    for bits in (64, 128, 256, 512, 1024):
        unit = 1 << bits
        low = isqrt((value.numerator << (2*bits))//value.denominator)
        if low >= unit*threshold:
            return 1
        if low+1 <= unit*threshold:
            return -1
    raise SystemExit("Unresolved after 1024 fractional bits")


def limits(h, scale, norms, rel, rms, free):
    safe, defeated = [], []
    for k in range(1, 25):
        thresholds = {4, 6} if free else {4}
        for n, rad in norms.items():
            d = F(n if rel else 1, 2**k)
            for t in tuple(thresholds):
                gap = t if n in PRIMES else abs(h[n])*(1-F(5, 4)*d*d)-t
                if compare_root(rad, gap/d) >= 0:
                    thresholds.remove(t)
            if n in PRIMES:
                multiplier = F(2 if rms else 1)
                if compare_root(multiplier, n/d) >= 0:
                    continue
                contribution = d*abs(h[n-1]+h[n+1])/2-scale*multiplier*d**3/6
                if contribution > 0 and compare_root(multiplier, (8 if free else 4)/contribution) > 0:
                    defeated.append((-k, n))
        safe.extend((k, t) for t in thresholds)
    k, t = min(safe, default=(0, 0))
    neg, n = min(defeated, default=(0, 0))
    return k, t, -neg, n


def margins(rows, test, details):
    for m in (4, 7, 8, 10):
        h, scale = prepare(m)
        records = {}
        improved = False
        for sampled in (0, 1):
            norms = norm_data(h, sampled)
            for rel, rms, free in product(range(2), repeat=3):
                args = sampled, rel, rms, free
                values = limits(h, scale, norms, rel, rms, free)
                records[args] = values
                case = (m, *args)
                row = (*case, *values)
                test(case, "margins", list(map(str, row)) == next(rows))
                if details:
                    print(*row)
                low, _, high, prime = values
                test(case, "order", low > high > 0)
                test(case, "within sixteen", low-high <= 4, True)
                if not free and m == 10:
                    test(case, "high prime", prime > 50, True)
                if free:
                    x, _, y, _ = records[sampled, rel, rms, 0]
                    test(case, "free threshold", low <= x and high <= y)
                if rms:
                    x, _, y, _ = records[sampled, rel, 0, free]
                    test(case, "same lower", low == x)
                    test(case, "RMS upper", high >= y, True)
                    improved |= high > y
        test(m, "strict reduction", improved, True)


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

    shapes(read("distortions.csv", "a n prime integral_scaled integral_zero integral_dark "
                "sampled_scaled sampled_zero sampled_dark", 600), test, details)
    margins(read("margins.csv", "M sampled relative rms free lower_k threshold upper_k n", 64),
            test, details)
    print("409 checked 600 distorted lamps and 64 speed comparisons.")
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
