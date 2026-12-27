"""338. Compare three wave counts with and without mixed launches."""
import csv
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 1 << 128


def wave_table(m, radius):
    # All intervals in units of 2^-128. δ = ν²/(4R²) = (w−R)².
    roots = []
    delays = []
    for n in range(2*m+1):
        target = (radius*radius+n*n)*UNIT**2
        lo = isqrt(target)
        hi = lo+(lo*lo < target)
        roots.append((lo, hi))
        low = (lo-radius*UNIT)**2//UNIT
        high = -(-((hi-radius*UNIT)**2)//UNIT)
        delays.append((low, high))
    return roots, delays


def lag(a, b, radius, roots):
    low, high = roots[a+b]
    x, y = roots[abs(a-b)]
    low += x
    high += y
    # Δ=ab(1−2R/(w_{a+b}+w_{a−b})).
    num = 2*a*b*radius*UNIT**2
    return a*b*UNIT-((num+low-1)//low), a*b*UNIT-num//high


def alternative(a, b, delays):
    lo, hi = delays[a+b]
    x, y = delays[a]
    u, v = delays[b]
    return (lo-y-v)//2, (hi-x-u+1)//2


def missed(a, b, radius, interval):
    lo, hi = interval
    if 2*lo >= UNIT:
        return True
    if 2*hi < UNIT:
        return False
    # Compare 4Rab ≤ (2ab−1)(w_{a+b}+w_{a−b}).
    x = radius**2+(a+b)**2
    y = radius**2+(a-b)**2
    scale = (2*a*b-1)**2
    left = (4*radius*a*b)**2-scale*(x+y)
    return left <= 0 or left**2 <= 4*scale**2*x*y


def trillionths(numer, denom=(UNIT, UNIT)):
    lo = 10**12*numer[0]//denom[1]
    hi = 10**12*numer[1]//denom[0]
    assert lo == hi, ("Unsettled rounding", numer, denom)
    return lo


def rates(m, radius):
    roots, delays = wave_table(m, radius)
    above = [0]*(m+1)
    errors = 0
    for a in range(1, m+1):
        left = 0
        for b in range(1, m+1):
            low, high = lag(a, b, radius, roots)
            slow, shigh = alternative(a, b, delays)
            assert max(above[b], left) < low <= high < slow <= shigh
            above[b] = left = high
            errors += missed(a, b, radius, (low, high))
            if a == b:
                assert low*UNIT*radius**2 <= (a*a*UNIT-low)**2
                assert high*UNIT*radius**2 >= (a*a*UNIT-high)**2
    small = lag(1, 1, radius, roots)
    big = lag(m, m, radius, roots)
    other = alternative(m, m, delays)
    raw = not errors
    assert raw == (2*radius**2 > (2*m*m-1)**2)
    corrected = radius >= m*m-1
    if corrected:
        assert big[1]-small[0] < UNIT
    else:
        assert big[0]-small[1] >= UNIT
    return (m, radius, trillionths(small), trillionths(big), trillionths(other),
            trillionths(other, big), errors, int(raw), int(corrected))


def radius_rows():
    for m in (2, 3, 4, 5, 7, 8, 16, 31, 32, 64, 127, 128):
        d = m*m
        f = isqrt((2*d-1)**2//2)
        for radius in sorted({d-2, d-1, d, f, f+1, 2*d}):
            yield rates(m, radius)


def accepted(r):
    t = r//4
    return Q(r*(1+2*t)-4*t*(t+1), r*r)


def clock_rows():
    probs = [None]+[accepted(r) for r in range(1, 2049)]
    exceeds = [False]+[v > Q(1, 4) for v in probs[1:]]
    for m in range(2, 33):
        d = m*m
        s = 1 << (d-1).bit_length()
        first = stable = None
        for marks in range(1, 2*s+1):
            sizes = [marks//gcd(marks, gap) for gap in range(1, d)]
            if first is None and 1 not in sizes:
                first = marks
            if stable is None and not any(exceeds[r] for r in sizes):
                stable = marks
            if marks == d:
                row = [probs[r] for r in sizes]
                peak = max(row)
                gap_at_peak = 1+row.index(peak)
            if marks == 2*d-1:
                near = max(probs[r] for r in sizes)
        assert first == d and stable == 2*s
        yield m, d, s, first, stable, peak, gap_at_peak, near


def controls():
    for m in range(2, 9):
        d = m*m
        terms = [(r, t, r*t) for r in range(1, m+1) for t in range(1, m+1)]
        for marks in (d//2, d-1, d, d+1):
            # Grid integration of each exponential vanishes unless
            # every coordinate frequency is a multiple of its grid size.
            def overlap(a, b, c):
                return sum((a-r) % m == (b-t) % m == (c-k) % marks == 0
                           for r, t, k in terms)

            weight2 = sum(overlap(*term) for term in terms)
            assert weight2 == d
            true = false = 0
            for a, b, target in terms:
                for c in range(1, d+1):
                    value = overlap(a, b, c)
                    assert value == int((c-target) % marks == 0)
                    if c == target:
                        true += value
                    else:
                        false += value
            yield m, marks, d*marks, weight2, true, false


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("lag.csv", "M R min12 max12 other12 ratio12 misses raw corrected", radius_rows())
    save("aliases.csv", "M D S scan mark worst first_gap near", clock_rows())
    save("controls.csv", "M L points weight2 true false", controls())
