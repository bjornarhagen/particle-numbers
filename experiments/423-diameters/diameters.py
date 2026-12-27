"""Real sums and relative directions on fixed diameters."""

import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import ceil, comb, factorial, floor
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIZES = 1, 2, 3, 4, 8, 10, 21, 100
SPEEDS = tuple(map(F, "0 1/4 1/2 2/3 3/4 9/10 99/100 1".split()))
ERRORS = F(0), F(1, 48), F(1, 12)
HALF = F(1, 2)


def atan(q):
    total = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(96))
    return total, total+F(1, 193*q**193)


def outward(lo, hi, unit=10**24):
    assert lo <= hi
    return F(floor(lo*unit), unit), F(ceil(hi*unit), unit)


a, b = atan(5)
c, d = atan(239)
LOW, HIGH = outward(16*a-4*d, 16*b-4*c, 2**120)
assert 3 < LOW <= HIGH < F(22, 7)


@lru_cache(None)
def sine(t):
    u = t % 1
    sign = -1 if u > HALF else 1
    u %= HALF
    u = min(u, HALF-u)
    if u == 0:
        return F(0), F(0)
    if u == F(1, 4):
        return F(sign), F(sign)
    x = u*(LOW+HIGH)
    poly = sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(18))
    err = u*(HIGH-LOW) + x**37/factorial(37)
    return outward(sign*poly-err, sign*poly+err)


def rounded(lo, hi):
    v = floor(lo*10**12+HALF)
    assert v-HALF < lo*10**12 <= hi*10**12 < v+HALF
    return v


def margins(M, delta):
    if delta == 0:
        return 10**12, 10**12
    s, t = sine(delta/2)
    average = rounded(s/(delta*HIGH), t/(delta*LOW))
    if M == 1:
        return rounded(*sine(delta/2+F(1, 4))), average
    x = delta/(2*M)
    sl, sh = sine(x)
    cl, ch = sine(x+F(1, 4))
    assert sl > 0 and cl >= 0 and s >= 0
    return rounded(s*cl/(M*sh), t*ch/(M*sl)), average


def signed(t):
    return (t+HALF) % 1-HALF


def triangle(t, radius):
    branch = floor(t+HALF)
    offset = t-branch
    assert abs(offset)+radius < HALF
    return offset if branch % 2 == 0 else -offset


def real_pair(y, J):
    # Smoothing at these shifts leaves each sampled value unchanged.
    a, b = F(1, 4*J), F(1, 8*J)
    first = [triangle(t-a, b) for t in y]
    other = [HALF+triangle(t-a-HALF, b) for t in y]
    assert all((v-w) % 1 == 0 or (v+w) % 1 == 0 for v, w in zip(first, other))
    return first


def recover(reports, boundary):
    if boundary:
        return int(abs(signed(reports[0])) > F(1, 4))
    first = reports[0]
    last = first
    for next_angle in reports[1:]+[(-first) % 1]:
        move = signed(next_angle-last)
        assert abs(move) < HALF
        last += move
    assert (first+last).denominator == 1
    return int(first+last) % 2


def interpolant(y, origin, G, delta):
    a = min(HALF, delta*G)
    v = 2*a/G
    assert v <= 2*delta
    nodes = sorted((t-origin) % 1 for t in y) + [F(1)]
    assert nodes[0] == 0 and nodes[1] == G and -a+v*G == a
    for left, right in zip(nodes[1:], nodes[2:]):
        length = right-left
        start = v if left == G else F(0)
        end = -v if right == 1 else F(0)
        b = length*start
        c = length*(-2*start-end)
        d = length*(start+end)
        # a + b*t + c*t^2 + d*t^3 on a normalized gap.
        assert a+b+c+d == a and b/length == start
        assert (b+2*c+3*d)/length == end
        if d:
            t = -c/(3*d)
            if 0 < t < 1:
                assert abs((b+2*c*t+3*d*t*t)/length) <= 2*delta
    assert end == -v
    # Moving a site across one period reverses the orientation.
    return [-a if t <= origin else a for t in y]


def common(left, right, eta):
    distance = signed(right-left)
    witness = (left+distance/2) % 1
    assert max(abs(signed(witness-angle)) for angle in (left, right)) <= eta
    return abs(distance)


@lru_cache(None)
def phase(sites, J, delta, eta):
    M = len(sites)
    y = [F(j, J) for j in sites]
    data = real_pair(y, J)
    gaps = [(u-t, t) for t, u in zip(y, y[1:]+[1+y[0]])]
    G, origin = max(gaps, key=lambda item: (item[0], -item[1]))
    sep = max(F(0), HALF-delta*G)
    boundary = M == 1 and 0 < delta <= HALF and 2*eta == sep
    ok = 2*eta < sep or boundary
    if ok:
        for n in [2, 3]:
            for pattern in [1, -1]:
                seen = [(F(n, 2)+delta*x+eta*pattern**i) % 1
                        for i, x in enumerate(data)]
                assert recover(seen, boundary) == n % 2
    elif M == 1:
        slope = 2*delta if delta <= HALF else F(16, 15)
        assert slope <= 2*delta
        radius = F(1, 16)
        peak = slope*(HALF-radius/2)
        assert peak == slope*F(15, 32)
        common(peak/2, HALF-peak/2, eta)
    else:
        for h in interpolant(y, origin, G, delta):
            assert common(h/2, HALF-h/2, eta) == sep
    return sep, int(ok)


def regular(tests):
    grid = {}
    for M in SIZES:
        for delta in SPEEDS:
            real, avg = margins(M, delta)
            exact = int(delta <= HALF if M == 1 else delta < 1)
            readings = [phase(tuple(range(M)), M, delta, err) for err in ERRORS]
            assert len({pair[0] for pair in readings}) == 1
            row = M, delta, real, avg, readings[0][0], exact, *(v for _, v in readings)
            grid[M, delta] = row
            yield row
    tests["quarter"] = grid[2, F(2, 3)][2] == 10**12//4
    for delta in SPEEDS[1:-1]:
        values = [grid[M, delta][2] for M in SIZES]+[grid[1, delta][3]]
        tests["order", delta] = all(a < b for a, b in zip(values, values[1:]))
    near = [grid[M, F(99, 100)] for M in SIZES]
    tests["3%"] = 100*near[1][2] < 3*near[1][3]
    for p, size in [(95, 10), (99, 21)]:
        tests[p] = next((r[0] for r in near if r[2]*100 > p*r[3]), None) == size
    for i, size in enumerate((3, 3, 4)):
        tests["first", ERRORS[i]] = next((M for M in SIZES if grid[M, 1][6+i]), None) == size


def positive(a, b):
    if b == 0:
        return a > 0
    if b > 0:
        return a >= 0 or 3*b*b > a*a
    return a > 0 and a*a > 3*b*b


def beats(x, y):
    return positive(x[0]-y[0], x[1]-y[1])


def corner(v, j):
    a, b = 0, 0
    for i, weight in enumerate(v):
        index = min((i-j) % 8, (j-i) % 8)
        if index == 3:
            b += weight
        else:
            a += weight*(-1, 0, 1, 0, 2)[index]
    return a, b


def pattern(sites):
    weights = Counter(sites)
    v = tuple(weights[i] for i in range(8))
    support = tuple(sorted(weights))
    corners = [corner(v, j) for j in support]
    score = corners[0]
    for pair in corners[1:]:
        if beats(score, pair):
            score = pair
    zero = (0, 0)
    good = beats(score, zero)
    tie = score == zero
    possible = good or (tie and not any(
        a == b == zero for a, b in zip(corners, corners[1:]+corners[:1])))
    sep, keep = phase(support, 8, F(1), F(0))
    assert keep == int(sep > 0)
    balanced = v[:4] == v[4:]
    if v == (4, 0, 4, 0, 0, 0, 0, 0):
        assert corners == [zero, zero] and tie and not possible
        assert not balanced and sep == 0
    return len(weights), v, score, (good, tie, possible, balanced, keep)


def menu(tests):
    tallies = [[0]*6 for _ in range(9)]
    best = [None]*9
    winners = [set() for _ in range(9)]
    for sites in combinations_with_replacement(range(8), 8):
        M, v, score, flags = pattern(sites)
        for i, add in enumerate((1, *flags)):
            tallies[M][i] += add
        if best[M] is None or beats(score, best[M]):
            best[M] = score
            winners[M].clear()
        if score == best[M]:
            winners[M].add(v)
    assert sum(t[0] for t in tallies) == 6435
    tests["zero"] = any(row[3] > row[1] for row in tallies)
    for M in range(1, 9):
        counts = tallies[M]
        win = winners[M]
        assert counts[0] == comb(8, M)*comb(7, M-1)
        if M >= 2:
            tests["positive", M] = positive(*best[M])
        if M in (2, 4, 8):
            stride = 8//M
            regular_set = {tuple(stride if j % stride == r else 0 for j in range(8))
                           for r in range(stride)}
            tests["regular", M] = win == regular_set
        if M == 3:
            seed = (2, 0, 3, 0, 0, 3, 0, 0)
            orbit = {s[i:]+s[:i] for s in (seed, seed[::-1]) for i in range(8)}
            tests["triple"] = len(win) == 16 and win == orbit
        yield M, *counts, *best[M], len(win), *min(win)


def save(name, fields, data, length):
    assert len(data) == length
    with (HERE/name).open("w", newline="", encoding="ascii") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(data)
    print("423", name, length)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests = {}
    rows = list(regular(tests))
    designs = list(menu(tests))
    save("margins.csv", "M delta real12 continuous12 separation real exact eta48 eta12",
         rows, 64)
    save("designs.csv", "M total positive zero real balanced exact A B winners "
         "v0 v1 v2 v3 v4 v5 v6 v7", designs, 8)
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
