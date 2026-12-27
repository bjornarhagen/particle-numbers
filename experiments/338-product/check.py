"""338. Check the two wave launches, clock marks and prepared control."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, lcm
from pathlib import Path


def read(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        yield from rows


SCALE = 2**112


def rates(n, radius):
    # Bound ν from the direct positive frequency minus carrier.
    square = (radius*radius+n*n)*SCALE*SCALE
    r = isqrt(square)
    v = 2*radius*(r-radius*SCALE)
    return v, v+2*radius*int(r*r != square)


def reject(a, b, radius, lo, hi):
    if lo >= 2*SCALE:
        return 1
    if hi < 2*SCALE:
        return 0
    # R(w_plus−w_minus) ≤ 2ab−1. Isolate w_plus, then w_minus.
    q = 2*a*b-1
    t = 4*a*b*radius**2-q*q
    return int(t <= 0 or t*t <= 4*radius**2*q*q*(radius**2+(a-b)**2))


def rate_check(m, radius):
    v = [rates(n, radius) for n in range(2*m+1)]
    u = 4*SCALE
    paired = {}
    errors = 0
    for b in range(1, m+1):
        for a in range(1, m+1):
            top = a*b*u
            p, q = v[a+b]
            x, y = v[abs(a-b)]
            # P uses a quarter cycle. The three-wave version uses half.
            lo, hi = top-q+x, top-p+y
            slo = top-2*(q-v[a][0]-v[b][0])
            shi = top-2*(p-v[a][1]-v[b][1])
            assert 0 < lo <= hi < slo <= shi
            if a > 1:
                assert paired[a-1, b][1] < lo
            if b > 1:
                assert paired[a, b-1][1] < lo
            paired[a, b] = lo, hi
            if a == b:
                # dₐ equals the squared quarter-cycle rate divided by R².
                assert p*p <= hi*u*radius**2 and q*q >= lo*u*radius**2
            errors += reject(a, b, radius, lo, hi)
    lo, hi = paired[m, m]
    x, y = paired[1, 1]
    raw = 2*hi < u
    assert raw or 2*lo >= u
    adjusted = hi-x < u
    assert adjusted or lo-y >= u
    d = m*m
    assert raw == (errors == 0) == (radius*radius > 2*d*(d-1))
    assert adjusted == (radius > d-2)
    return [(Q(l, base), Q(h, cap)) for l, h, base, cap in
            ((x, y, u, u), (lo, hi, u, u), (slo, shi, u, u), (slo, shi, hi, lo))], (
                errors, int(raw), int(adjusted))


def below(pair, target):
    if pair[1] < target:
        return True
    assert pair[0] >= target, ("Straddled upper threshold", pair, target)
    return False


def above(pair, target):
    if pair[0] > target:
        return True
    assert pair[1] <= target, ("Straddled lower threshold", pair, target)
    return False


def radius_rows(details, misses):
    rows = read("lag.csv", "M R min12 max12 other12 ratio12 misses raw corrected")
    count = 0
    for m in (2, 3, 4, 5, 7, 8, 16, 31, 32, 64, 127, 128):
        d = m*m
        f = isqrt(2*d*(d-1))
        assert 2*f*f < (2*d-1)**2 < 2*(f+1)**2
        radii = [d-2, d-1, d]+([f] if f != d else [])+[f+1, 2*d]
        for r in radii:
            row = tuple(map(int, next(rows)))
            count += 1
            bounds, flags = rate_check(m, r)
            assert row[:2] == (m, r) and row[6:] == flags
            for (lo, hi), field in zip(bounds, row[2:6]):
                assert field <= 10**12*lo <= 10**12*hi < field+1, (row, lo, hi)
            if details:
                print(*row)
            if m < 8:
                continue
            if not above(bounds[3], Q(87, 50)):
                misses.append(f"M={m} R={r} lag ratio at most 1.74")
            if not below(bounds[3], Q(7, 4)):
                misses.append(f"M={m} R={r} lag ratio at least 1.75")
            if r == d-1:
                scaled = tuple(v*d*d/2 for v in bounds[0])
                if not (above(scaled, Q(1, 2)) and below(scaled, Q(11, 20))):
                    misses.append(f"M={m} R={r} scaled tolerance outside (0.50, 0.55)")
                if 10*flags[0] < d:
                    misses.append(f"M={m} R={r} fewer than 10% uncorrected misses")
    assert next(rows, None) is None
    return count


def divide_exact(poly, divisor):
    """Integer polynomial division in increasing coefficient order."""
    assert divisor[-1] == 1
    quotient = [0]*max(0, len(poly)-len(divisor)+1)
    for i in reversed(range(len(quotient))):
        quotient[i] = poly[i+len(divisor)-1]
        for j, coeff in enumerate(divisor):
            poly[i+j] -= quotient[i]*coeff
    assert not any(poly), poly
    return tuple(quotient)


@lru_cache(maxsize=None)
def primitive(q):
    coefficients = [-1]+[0]*(q-1)+[1]
    for i in range(1, q):
        if q % i == 0:
            coefficients = list(divide_exact(coefficients, primitive(i)))
    return tuple(coefficients)


def direct(m, marks, answers):
    # Each tick of phase below means one q-th of a lap.
    q = lcm(m, marks)
    unit = primitive(q)
    grid = []
    energy = [0]*q
    for u in range(0, q, q//m):
        for v in range(0, q, q//m):
            for w in range(0, q, q//marks):
                weight = [(-a*u-b*v-a*b*w) % q
                          for a in range(1, m+1) for b in range(1, m+1)]
                grid.append((u, v, w, weight))
                for f in weight:
                    for g in weight:
                        energy[(f-g) % q] += 1
    assert len(grid) == m*m*marks
    energy[0] -= m*m*len(grid)
    divide_exact(energy, unit)
    for (a, b, c), hit in answers.items():
        value = [0]*q
        for u, v, w, weight in grid:
            phase = a*u+b*v+c*w
            for f in weight:
                value[(phase+f) % q] += 1
        value[0] -= int(hit)*len(grid)
        divide_exact(value, unit)


def arc_probability(r):
    # Scale the circle to 8r. Each of the two arcs has length 2r.
    area = 0
    for j in range(r):
        for center in (8*j-8*r, 8*j, 8*j+8*r):
            area += max(0, min(r, center+r)-max(-r, center-r))
    probability = Q(area, 2*r*r)
    t = r//4
    assert probability == Q(1+2*t, r)-Q(4*t*(t+1), r*r)
    return probability


def clocks(details, misses):
    rows = read("aliases.csv", "M D S scan mark worst first_gap near")
    # A reduced denominator r with r dividing L first occurs at d=L/r.
    by_marks = [[] for _ in range(2049)]
    for r in range(1, len(by_marks)):
        probability = arc_probability(r)
        for marks in range(r, len(by_marks), r):
            by_marks[marks].append((probability, marks//r))
    for m in range(2, 33):
        d = m**2
        s = 1
        while s < d:
            s *= 2
        full = []
        single = []
        for marks in range(1, 2*s+1):
            peak, neg = max((p, -gap) for p, gap in by_marks[marks] if gap < d)
            if peak < 1:
                full.append(marks)
            if peak <= Q(1, 4):
                single.append(marks)
            if marks == d:
                worst, first = peak, -neg
            if marks == 2*d-1:
                near = peak
        assert full == list(range(d, 2*s+1)) and single == [2*s]
        expected = (m, d, s, full[0], single[0], worst, first, near)
        row = next(rows)
        assert tuple(map(Q, row)) == expected, (row, expected)
        if details:
            print(*row)
        if m % 2 == 0 and worst != Q(1, 2):
            misses.append(f"M={m} worst acceptance at {d} marks was {worst} (expected 1/2)")
        if m % 2 and worst > Q(1, 3):
            misses.append(f"M={m} worst acceptance at {d} marks exceeded 1/3")
        if m >= 8 and near >= Q(13, 50):
            misses.append(f"M={m} at {2*d-1} marks acceptance reached {near}")
    assert next(rows, None) is None


def control_rows(details, misses):
    rows = read("controls.csv", "M L points weight2 true false")
    for m in range(2, 9):
        d = m*m
        for marks in (d//2, d-1, d, d+1):
            hits = 0
            true = 0
            answers = {}
            columns = {(a % m, b % m, (a*b) % marks)
                       for a in range(1, m+1) for b in range(1, m+1)}
            assert len(columns) == d
            for a in range(1, m+1):
                for b in range(1, m+1):
                    target = a*b
                    first = 1+(target-1) % marks
                    matching = range(first, d+1, marks)
                    hits += len(matching)
                    for c in list(range(1, d+1))+[target+marks]:
                        yes = (a % m, b % m, c % marks) in columns
                        assert yes == (c == target+marks or c in matching)
                        answers[a, b, c] = yes
                        if c == target:
                            true += int(yes)
            if m <= 3:
                direct(m, marks, answers)
            false = hits-true
            assert true == d
            if marks == d-1:
                assert false == 2 and answers[m, m, 1] and answers[1, 1, d]
            if marks >= d:
                assert not false
            row = next(rows)
            expected = (m, marks, d*marks, len(columns), true, false)
            assert tuple(map(int, row)) == expected, (row, expected)
            if details:
                print(*row)
            if marks == d//2:
                if (m % 2 and false <= d) or (not m % 2 and false != d):
                    misses.append(f"M={m} at {marks} marks had {false} false hits")
    assert next(rows, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    misses = []
    count = radius_rows(args.details, misses)
    clocks(args.details, misses)
    control_rows(args.details, misses)
    print(f"338 checked {count} lag rows, 31 finite clocks and 28 prepared controls")
    for miss in misses:
        print("Miss", miss)
    if not misses:
        print("All predictions held")
