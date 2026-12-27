"""344. Independent verification by summing wave rates and solving all rows."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


T = 2**176
SMALL = (2, 3, 4, 5, 8, 12, 16, 24, 32)


def records(filename, names):
    with Path(__file__).with_name(filename).open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == names.split()
        for row in reader:
            assert len(row) == len(names.split())
            yield list(map(int, row))


def verify(x, reported, scale=1):
    assert scale > 0
    a, b = x
    assert reported*scale <= 10**9*a <= 10**9*b < (reported+1)*scale, (reported, x)


def less(pair, other):
    if pair[1] < other[0]:
        return True
    assert pair[0] >= other[1], ("Unresolved inequality", pair, other)
    return False


def between(x, low, high):
    return less((low, low), x) and less(x, (high, high))


def rate(k):
    t = k*k*T*T
    s = isqrt(t+T*T)
    upper = s+(s*s < t+T*T)
    # Rationalize the difference to enclose g(k).
    return t//(upper+T), -(-t//(s+T))


def minus(x, y):
    return x[0]-y[1], x[1]-y[0]


def absolute(x):
    return max(0, x[0], -x[1]), max(-x[0], x[1])


def product(x, y):
    a, b = x
    c, d = y
    corners = (a*c, a*d, b*c, b*d)
    return min(corners), max(corners)


def check_edges(details, misses):
    rows = records("edges.csv", "M short9 full9 wide9 raw midpoint")
    # Prefix sums of g itself for nonnegative arguments. g(0) vanishes.
    prefix = [(0, 0)]
    for k in range(5*16384+1):
        lower, upper = rate(k)
        prefix.append((prefix[-1][0]+lower, prefix[-1][1]+upper))

    def total(k, n):
        return tuple(prefix[k+n+1][t]+prefix[k-n+1][t] for t in (0, 1))

    def lag(k, a):
        gain = minus(total(k, 2*a), total(k, 0))
        return minus((4*T*a*a,)*2, gain)

    def works(k, adjust):
        peak = lag(k, m)
        if adjust:
            return less(minus(peak, lag(k, 1)), (4*T,)*2)
        return less(peak, (2*T,)*2)

    for m in (2**i for i in range(1, 15)):
        row = next(rows)
        assert row[0] == m
        previous = (4*T*m*m,)*2
        for j, k in enumerate((2*m-1, 2*m, 3*m), 1):
            value = lag(k, m)
            verify(value, row[j], 4*T)
            assert 0 < value[0] and less(value, previous)
            previous = value
        assert previous[1] < T
        for adjust, cutoff in enumerate((64, 2048)):
            minimum = row[4+adjust]
            assert 2*m-1 <= minimum <= 3*m
            assert works(3*m, adjust) and works(minimum, adjust)
            if minimum > 2*m-1:
                assert not works(minimum-1, adjust)
            outcome = works(2*m, adjust)
            assert outcome == (minimum <= 2*m)
            if outcome != (m < cutoff):
                mode = "midpoint" if adjust else "raw"
                misses.append(f"M={m} {mode} at K=2M worked = {outcome}")
        if details:
            print(*row)
    assert next(rows, None) is None


def eliminate(h, size):
    # Solve a trial system with a full, unreflected matrix on a fixed grid.
    mid = [(lo+hi)//2 for lo, hi in h]
    a = [[mid[abs(i-j)] for j in range(size)]+[T] for i in range(size)]
    for k in range(size):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1, size):
            factor = a[i][k]*T//pivot
            for j in range(k+1, size+1):
                a[i][j] -= factor*a[k][j]//T
    x = [0]*size
    for i in reversed(range(size)):
        tail = sum(a[i][j]*x[j] for j in range(i+1, size))
        x[i] = (T*a[i][-1]-tail)//a[i][i]

    # Use the true interval matrix to bound the final error of this trial.
    worst = 0
    for i in range(size):
        lo = hi = -T*T
        for j in range(size):
            lower, upper = h[abs(i-j)]
            p, q = lower*x[j], upper*x[j]
            lo += min(p, q)
            hi += max(p, q)
        worst = max(worst, -lo, hi)
    pad = (20*size*worst+T-1)//T
    assert pad*10**20 < T
    # Symmetry of the true solution allows intersection of reflected bounds.
    return [(max(u, v)-pad, min(u, v)+pad) for u, v in zip(x, reversed(x))]


def kernel(g, count):
    h = []
    for i in range(count):
        low = g[i+1][0]+g[abs(i-1)][0]-2*g[i][1]
        high = g[i+1][1]+g[abs(i-1)][1]-2*g[i][0]
        assert low > 0
        h.append((low//2, -(-high//2)))
    for i, factor in ((1, 20), (2, 10)):
        assert factor*(h[i-1][0]+h[i+1][0]-2*h[i][1]) > T
    return h


def field(jobs, g, n):
    low = high = 0
    for j, weight in jobs:
        x, y = product(weight, g[abs(n+j)])
        low += x
        high += y
    return low, high


def ordered_pair(jobs, g, a, b, denominator):
    lo = hi = norm_lo = norm_hi = 0
    slow_lo = slow_hi = fast_lo = fast_hi = 0
    for j, w in jobs:
        if j == -a:
            assert abs(j+a+b) == abs(j+a-b)
            continue
        z = minus(g[abs(j+a+b)], g[abs(j+a-b)])
        if j+a < 0:
            assert z[1] < 0
        else:
            assert z[0] > 0
        p, q = product(w, z)
        lo += p
        hi += q
        norm = product(absolute(w), absolute(z))
        norm_lo += norm[0]
        norm_hi += norm[1]
        sign = 1 if (j+a > 0) == (w[0] > 0) else -1
        assert (p > 0 if sign > 0 else q < 0)
        slow_lo += (denominator-sign)*p
        slow_hi += (denominator-sign)*q
        fast_lo += (denominator+sign)*p
        fast_hi += (denominator+sign)*q
    expected = 4*a*b*T*T
    assert lo <= expected <= hi and (hi-lo)*10**12 < 4*T*T
    assert norm_lo > 0
    target = (denominator*expected,)*2
    slow = absolute(minus((slow_lo, slow_hi), target))
    fast = absolute(minus((fast_lo, fast_hi), target))
    worst = tuple(max(p, q) for p, q in zip(slow, fast))
    return (norm_lo, norm_hi), less(worst, (2*denominator*T*T,)*2)


def check_clocks(details, misses):
    rows = records("clocks.csv", "M count min9 max9 W9 squared9 A9 scaled9")
    tolerance = {}
    for m in SMALL:
        row = next(rows)
        length = 4*m-1
        assert row[:2] == [m, length]
        g = [rate(k) for k in range(length+1)]
        c = eliminate(kernel(g, length), length)
        assert all(x <= y and (x > 0 or y < 0) for x, y in c)
        low = tuple(min(pair[t] for pair in c) for t in (0, 1))
        high = tuple(max(pair[t] for pair in c) for t in (0, 1))
        assert low[0] >= -21*T and high[1] <= 21*T
        w = tuple(sum(absolute(pair)[t] for pair in c) for t in (0, 1))
        assert (4*m-4)*T < w[0] <= w[1] <= (4*m+220)*T
        deviations = [absolute(minus(pair, (T, T))) for pair in c]
        squared = tuple(sum(pair[t]**2 for pair in deviations) for t in (0, 1))
        assert squared[1] <= 400*T*T
        for bounds, report in zip((low, high, w), row[2:5]):
            verify(bounds, report, T)
        verify(squared, row[5], T*T)
        # Compare one copy of each reflected pair, including the center once.
        half = c[:2*m]
        if low[1] < 0:
            misses.append(f"M={m} includes a negative coefficient")
        if not all(less(v, half[0]) for v in half[1:]):
            misses.append(f"M={m} outermost coefficient did not win")
        if not all(less(half[1], v) for i, v in enumerate(half) if i != 1):
            misses.append(f"M={m} second coefficient was not smallest")

        jobs = list(zip(range(1-2*m, 2*m), c))
        base = field(jobs, g, 0)
        for n in range(-2*m, 2*m+1):
            p, q = minus(field(jobs, g, n), base)
            assert p <= n*n*T*T <= q and (q-p)*10**12 < T*T
        amplitudes = {}
        passed = True
        for b in range(1, m+1):
            for a in range(1, m+1):
                size, ok = ordered_pair(jobs, g, a, b, 3*m*m)
                assert size[1] <= 2*m*T*w[0]
                amplitudes[a, b] = size
                passed &= ok
        peak = tuple(max(pair[t] for pair in amplitudes.values()) for t in (0, 1))
        verify(peak, row[6], 4*T*T)
        tolerance[m] = tuple(Q(2*T*T, x) for x in reversed(peak))
        scaled = tuple(m*m*x for x in tolerance[m])
        verify(scaled, row[7])
        assert passed == less((Q(1, 3),)*2, scaled)
        if m >= 16 and not between(scaled, Q(32, 100), Q(35, 100)):
            misses.append(f"M={m} scaled tolerance outside (0.32, 0.35)")
        if not less(amplitudes[m, m], amplitudes[1, m]):
            misses.append(f"M={m} A(1,M) did not exceed A(M,M)")
        if details:
            print(*row, "adverse clocks passed", passed)
    assert next(rows, None) is None
    return tolerance


def balanced_fields(j, m, c):
    # Even sum and odd difference of the shifted g values.
    fields = {}
    signed = {}
    for n in range(-2*m, 2*m+1):
        x = rate(j+n)
        y = rate(j-n)
        fields[n] = product(c, (x[0]+y[0], x[1]+y[1]))
        signed[n] = product(c, minus(x, y))
    return fields, signed


def check_distant(details, misses, tolerance):
    rows = records("distant.csv", "M J time9 error9 relative9 scaled9")
    unit = 4*T*T
    assert 4*Q(101, 100)*Q(8, 7)**5/64 < Q(1, 8)
    for m in SMALL+(64, 128, 256):
        row = next(rows)
        j = 8*m**2
        assert row[:2] == [m, j]
        if m >= 5:
            assert Q(16*T, rate(2)[0]) < 4*m-4
        # Enclose C by taking the square root of (1+J²)^3.
        target = (1+j*j)**3*T*T
        low = isqrt(target)
        c = low, low+(low*low < target)
        verify(c, row[2], 8*T)
        assert c[1]*100 <= 101*j**3*T and j-2*m >= Q(7*j, 8)
        bound = tuple(Q(4*x*m**4, T*(j-2*m)**5) for x in c)
        assert bound[1] < Q(1, 8)
        fields, signed = balanced_fields(j, m, c)
        max_err = (0, 0)
        max_a = (0, 0)
        best = (Q(1), Q(1))
        for b in range(1, m+1):
            for a in range(1, m+1):
                gain = minus(fields[a+b], fields[abs(a-b)])
                size = minus(signed[a+b], signed[a-b])
                assert 0 < size[0] <= size[1] <= 4*T*c[0]*m
                if (a, b) == (m, m):
                    assert size[0] >= 2*T*c[1]*m
                err = absolute(minus(gain, (unit*a*b,)*2))
                assert Q(err[1], unit) < bound[0]
                max_err = tuple(map(max, max_err, err))
                max_a = tuple(map(max, max_a, size))
                clearance = minus((unit//2,)*2, err)
                allowed = Q(clearance[0], size[1]), Q(clearance[1], size[0])
                best = tuple(map(min, best, allowed))
        err = tuple(Q(x, unit) for x in max_err)
        relative = tuple(Q(x, 4*T*m*y) for x, y in zip(max_a, reversed(c)))
        scaled = tuple(x*m**7 for x in best)
        for pair, digit in zip((err, relative, scaled), row[3:]):
            verify(pair, digit)
        if m >= 5:
            if not between(err, Q(60, 1000), Q(65, 1000)):
                misses.append(f"M={m} maximum mismatch outside (0.060, 0.065)")
            if not between(scaled, Q(84, 100000), Q(87, 100000)):
                misses.append(f"M={m} distant tolerance outside (0.00084, 0.00087)")
        if m in tolerance and not less(best, tolerance[m]):
            misses.append(f"M={m} two distant carriers were at least as tolerant")
        if details:
            print(*row)
    assert next(rows, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    misses = []
    check_edges(args.details, misses)
    thresholds = check_clocks(args.details, misses)
    check_distant(args.details, misses, thresholds)
    print("344 checked 14 equal-weight rows, 9 calibrated clocks and 12 distant pairs")
    for miss in misses:
        print("Miss", miss)
    if not misses:
        print("All predictions held")
