"""353. Independent normalized root formula and rational radius sensitivity."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
T = 10**56
QUARTER = T//4


class Tests:
    def __init__(self):
        self.hits = 0
        self.missed = []
        self.open = []

    def record(self, key, name, agrees, result):
        if not agrees or result is None:
            self.open.append((key, name))
        elif result:
            self.hits += 1
        else:
            self.missed.append((key, name))


def table(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def floor_root(x, r):
    lo, hi = 0, 1 << ((x.bit_length()+r-1)//r)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**r <= x:
            lo = mid
        else:
            hi = mid
    assert lo**r <= x < (lo+1)**r
    return lo


def normalized(n, x, r):
    """Enclose T F(n/X) and T (Phi - true root)/g. Here x is X."""
    if r == 2:
        # The exact fourth-power identity avoids subtracting close roots.
        u = isqrt(n*T*T//x)
        z = isqrt((x*x+n*n)*T*T//(2*x*x))
        base = T+n*T//x-u+z
        lo = (u-T)**4//(2*(base+2)*T*T)
        hi = -(-(u+1-T)**4//(2*(base-1)*T*T))
        return (u+lo, u+1+hi), (2*x*lo, 2*x*hi)

    # F = 1+L(y-1)+W(S²-S sqrt(a²+y²)), with W=U/S.
    d, p, w = 2*r-1, r*(r+1), 3*(r-1)
    denominator = p*d*x
    constant = denominator+(4*r-2)*d*(n-x)+w*3*r*x
    radical = isqrt(3*r*((r+1)*x*x+d*n*n)*T*T)
    lo = (constant*T-w*(radical+1))//denominator
    hi = -((w*radical-constant*T)//denominator)
    true = floor_root(n*T**r//x, r)
    return (lo, hi), (r*x*(lo-true-1), r*x*(hi-true))


def distance(f, scale, x, r):
    # Floor and ceiling for Phi in units of 1/T², then distance divided by g.
    lo, hi = f[0]*scale, f[1]*(scale+1)
    error = hi-lo
    nearest = (lo+T*T//2)//(T*T)
    gap = abs(lo-nearest*T*T)
    return max(0, gap-error)*r*x//(scale+1), -((-(gap+error)*r*x)//scale)


def decision(distance_bounds):
    if distance_bounds[1] <= QUARTER:
        return 1
    if distance_bounds[0] > QUARTER:
        return 0
    raise ArithmeticError("Unresolved angle")


def rounded(bounds):
    a, b = ((x*10**9+T//2)//T for x in bounds)
    if a != b:
        raise ArithmeticError("Unresolved rounding")
    return a


def compare(success, failure):
    assert not (success and failure)
    return True if success else False if failure else None


def check_range(start, r, saved, tests, details):
    count = floor_root(start, 4)
    maxima = [[-T, -T] for _ in range(count)]
    scales = {}
    least = [2*r*start*T]*2
    powers = hits = extra = tested = 0
    for n in range(start, 2*start):
        index = ((n-start+1)*count-1)//start
        x = start+index*start//count
        if x not in scales:
            scales[x] = floor_root(x*T**r, r)
        phase, error = normalized(n, x, r)
        gap = distance(phase, scales[x], x, r)
        yes = decision(gap)
        if floor_root(n, r)**r == n:
            powers += 1
            hits += yes
            margin = QUARTER-gap[1], QUARTER-gap[0]
        else:
            extra += yes
            margin = gap[0]-QUARTER, gap[1]-QUARTER
        for side in (0, 1):
            least[side] = min(least[side], margin[side])
            maxima[index][side] = max(maxima[index][side], error[side])
        tested += 1
    assert len(scales) == count and tested == start
    first = maxima[0]
    later = list(map(max, zip(*maxima[1:])))
    worst = list(map(max, first, later))
    key = start, r
    row = (*key, count, powers, hits, extra, rounded(worst), rounded(least), tested)
    ok = next(saved) == list(map(str, row))
    tests.record(key, "range fields", ok, True)
    tests.record(key, "perfect", ok, hits == powers and not extra)
    tests.record(key, "error bound", ok, compare(
        3072*worst[1] <= 625*T, 3072*worst[0] > 625*T))
    tests.record(key, "margin", ok, compare(6*least[0] > T, 6*least[1] <= T))
    tests.record(key, "first block", ok, compare(first[0] >= later[1], first[1] < later[0]))
    if details:
        print("N", start, "r", r, "powers", powers, "hits", hits, "extra", extra,
              "error", rounded(worst), "margin", rounded(least))


def radical(x):
    v = isqrt(x.numerator*T*T//x.denominator)
    return Q(v, T), Q(v+1, T)


def scaled(lo, hi):
    assert lo <= hi
    return lo*T//1, -((-hi*T)//1)


def radius_change(r, n):
    # At n=X, rationalize the change in a/(sqrt(1+a²)+a).
    # The effective radius ratio goes from a to c=a+eps.
    eps = Q(1, n)
    a2 = Q(r+1, 2*r-1)
    a = radical(a2)
    s = radical(1+a2)
    c = a[0]+eps, a[1]+eps
    z = radical(1+c[0]**2)[0], radical(1+c[1]**2)[1]
    rw = Q(3*(r-1), r+1)

    def bound(i):
        j = 1-i
        numerator = rw*s[i]*(2*a[i]+eps)
        denominator = a[j]*(c[j]*s[j]+a[j]*z[j])*(s[j]+a[j])*(z[j]+c[j])
        return numerator/denominator, rw/(a[j]*(s[j]+a[j])**2)

    low, high = bound(0), bound(1)
    return scaled(low[0], high[0]), scaled(low[1], high[1])


def near(measured, predicted, tolerance):
    lo, hi = measured
    a, b = predicted
    return compare(100*lo >= (100-tolerance)*b and 100*hi <= (100+tolerance)*a,
                   100*hi < (100-tolerance)*a or 100*lo > (100+tolerance)*b)


def check_edge(r, j, saved, tests, details):
    n = (1 << j)**r
    x = n-(1 << (3*r*j//4))+(1 << (1+r*j//2))
    for start in (x, n):
        assert 256 <= start <= n < start+start//floor_root(start, 4)
    loss, slope = radius_change(r, n)
    # At the first count the nominal phase is exactly 2^j turns.
    assert 0 <= loss[0] and 2*loss[1]*(1 << j) < T*r*n
    first = decision(loss)
    phase, error = normalized(n, x, r)
    edge = decision(distance(phase, floor_root(x*T**r, r), x, r))
    exact = Q((r-1)*(2*r-1)*(r+1), 36*r**3)
    gamma = scaled(exact, exact)
    key = r, j
    values = [rounded(b) for b in (loss, slope, error, gamma)]
    row = (*key, n, x, *values, first, edge)
    ok = next(saved) == list(map(str, row))
    tests.record(key, "edge fields", ok, True)
    tests.record(key, "edge decision", ok, edge == 1)
    tests.record(key, "perturbed decision", ok, first == (r == 2))
    tests.record(key, "radius within 1 percent", ok, near(loss, slope, 1))
    if j >= 16:
        tests.record(key, "edge within 5 percent", ok, near(error, gamma, 5))
    if details:
        print("r", r, "j", j, "loss, D, error, gamma", *values,
              "power decisions", first, edge)


def check(details):
    tests = Tests()
    ranges = table("ranges.csv", "N r blocks powers hits false_yes max_error min_margin tested", 21)
    edges = table("edges.csv", "r j n X loss D error gamma start_yes edge_yes", 12)
    for r in range(2, 5):
        for n in (256, 623, 624, 4094, 4095, 4096, 65536):
            check_range(n, r, ranges, tests, details)
        for j in range(8, 21, 4):
            check_edge(r, j, edges, tests, details)
    assert next(ranges, None) is None and next(edges, None) is None
    assert tests.hits+len(tests.missed)+len(tests.open) == 159
    print("353 checked 21 full ranges and 12 pairs of edge readings.")
    print("Hits", tests.hits)
    print("Misses", len(tests.missed), tests.missed)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting the affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
