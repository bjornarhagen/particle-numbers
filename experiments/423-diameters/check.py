"""Independent sums, support enumeration and ambiguity checks for 423."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import ceil, comb, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SIZES = [1, 2, 3, 4, 8, 10, 21, 100]
DELTAS = [Q(0), Q(1, 4), Q(1, 2), Q(2, 3), Q(3, 4), Q(9, 10), Q(99, 100), Q(1)]
HALF = Q(1, 2)
QUARTER = Q(1, 4)


def read(name, header, length):
    with (ROOT/name).open(encoding="ascii", newline="") as src:
        rows = list(csv.reader(src))
    assert rows[0] == header.split() and len(rows) == length+1
    return iter(rows[1:])


def pi_bounds():
    total, tail = Q(0), Q(0)
    for q in (2, 3):
        term = Q(4, q)
        for k in range(96):
            total += term/(2*k+1)
            term /= -q*q
        tail += term/193
    u = 2**120
    return Q(floor(total*u), u), Q(ceil((total+tail)*u), u)


PI_A, PI_B = pi_bounds()


def distance(t):
    return min(t % 1, (-t) % 1)


def trunc(x, length):
    t = x
    result = x
    for j in range(1, length):
        t *= -x*x/((2*j)*(2*j+1))
        result += t
    return result


@lru_cache(None)
def cosine(turn):
    angle = QUARTER-distance(turn)
    if angle == 0:
        return Q(0), Q(0)
    if abs(angle) == QUARTER:
        v = 4*angle
        return v, v
    lo = 2*PI_A*abs(angle)
    hi = 2*PI_B*abs(angle)
    assert 0 < lo <= hi < PI_A/2
    scale = 10**24
    a = Q(floor(trunc(lo, 18)*scale), scale)
    b = Q(ceil(trunc(hi, 19)*scale), scale)
    return (a, b) if angle > 0 else (-b, -a)


def nearest(lo, hi):
    n = floor((lo+hi)*5*10**11+HALF)
    assert 2*n-1 < 2*10**12*lo <= 2*10**12*hi < 2*n+1
    return n


def averages(M, delta):
    pairs = [cosine(delta*distance(Q(j, M)-HALF)) for j in range(M)]
    grid = nearest(*(sum(vals)/M for vals in zip(*pairs)))
    if not delta:
        return grid, 10**12
    a, b = cosine(QUARTER-delta/2)
    return grid, nearest(a/(delta*PI_B), b/(delta*PI_A))


def triangle_samples(sites, J):
    # The first triangle rises on [-1/2,1/2], then falls.
    samples = []
    for j in sites:
        x = Q(4*j-1, 4*J)
        assert min(distance(x), distance(x-HALF)) > Q(1, 8*J)
        even = x if x < HALF else 1-x
        odd = x-HALF if x >= 0 else -x-HALF
        assert distance(even) == distance(odd+HALF)
        assert abs(even)+abs(odd) == HALF
        samples.append(even)
    return samples


def decode(angles, single):
    if single:
        x = distance(angles[0])
        assert x != QUARTER
        return int(x > QUARTER)
    v = angles[0]
    for a in angles[1:]+[1-angles[0]]:
        shifts = [k for k in range(floor(v)-1, floor(v)+2)
                  if v-HALF < a+k < v+HALF]
        assert len(shifts) == 1
        v = a+shifts[0]
    total = v+angles[0]
    assert total == int(total)
    return int(total) % 2


def common(h, eta):
    even = h/2
    odd = HALF-h/2
    mid = QUARTER if h >= 0 else -QUARTER
    assert distance(mid-even) <= eta and distance(mid-odd) <= eta
    return distance(even-odd)


def hard_pair(gaps, G, delta, eta, sep):
    at = gaps.index(G)
    lengths = gaps[at:]+gaps[:at]
    height = HALF-sep
    speed = 2*height/G
    assert 0 <= speed <= 2*delta and speed*G-height == height
    # Check the C1 interpolation from the Hermite data. On each
    # short gap only the first and last derivatives can be nonzero.
    slopes = [speed]+[Q(0)]*(len(gaps)-2)+[-speed]
    for span, p, q in zip(lengths[1:], slopes, slopes[1:]):
        assert span > 0
        if p and q:
            assert p == -q and abs(p) <= speed
        else:
            # Each derivative basis ranges between -1/3 and 1.
            assert abs(p)+abs(q) <= speed
        # Hermite data as cubic Bernstein control ordinates.
        b = [height, height+span*p/3, height-span*q/3, height]
        assert 3*(b[1]-b[0])/span == p and 3*(b[-1]-b[-2])/span == q
    assert slopes[0] == speed and slopes[-1] == -speed
    for j in range(len(gaps)):
        h = height if j > at else -height
        assert common(h, eta) == sep


@lru_cache(None)
def angular(sites, J, delta, eta):
    M = len(sites)
    tri = triangle_samples(sites, J)
    gaps = [Q(y-x, J) for x, y in zip(sites, sites[1:]+(sites[0]+J,))]
    G = max(gaps)
    sep = max(Q(0), HALF-delta*G)
    strict = all(delta*l+2*eta < HALF for l in gaps)
    endpoint = M == 1 and delta != 0 and delta+2*eta == HALF
    if strict or endpoint:
        for parity in (0, 1):
            for alternating in (True, False):
                reports = []
                for j, offset in enumerate(tri):
                    error = -eta if j % 2 and alternating else eta
                    reports.append((parity*HALF+delta*offset+error) % 1)
                assert decode(reports, endpoint) == parity
        return sep, 1
    if M == 1:
        slope = min(2*delta, Q(16, 15))
        left, right = slope*HALF, slope*Q(7, 16)
        peak = (left+right)/2
        assert peak == slope*Q(15, 32) and peak <= HALF
        common(peak, eta)
    else:
        hard_pair(gaps, G, delta, eta, sep)
    return sep, 0


def margins(tests, info):
    source = read("margins.csv",
                  "M delta real12 continuous12 separation real exact eta48 eta12", 64)
    by_delta = {u: [] for u in DELTAS}
    for M in SIZES:
        for delta in DELTAS:
            x, y = averages(M, delta)
            exact = int(x > 0 or (M == 1 and delta == HALF))
            trials = [angular(tuple(range(M)), M, delta, v)
                      for v in (Q(0), Q(1, 48), Q(1, 12))]
            row = (M, delta, x, y, trials[0][0], exact, *(out for _, out in trials))
            assert next(source) == list(map(str, row)), row
            by_delta[delta].append(row)
            if info:
                print("423 regular", *row)
    tests["quarter"] = 4*by_delta[Q(2, 3)][1][2] == 10**12
    for delta in DELTAS[1:-1]:
        prev = None
        ok = True
        for row in by_delta[delta]:
            ok &= (prev is None or prev < row[2]) and row[2] < row[3]
            prev = row[2]
        tests["strict", delta] = ok
    ratios = {r[0]: Q(r[2], r[3]) for r in by_delta[Q(99, 100)]}
    tests["small"] = ratios[2] < Q(3, 100)
    for pc, M in [(95, 10), (99, 21)]:
        tests["margin", pc] = min((n for n in ratios if 100*ratios[n] > pc),
                                  default=0) == M
    for i, M in enumerate((3, 3, 4), 6):
        tests["first", i] = min((row[0] for row in by_delta[1] if row[i]),
                                default=0) == M


def reduced_table():
    powers = [(1, 0, 0, 0)]
    for _ in range(12):
        a, b, c, d = powers[-1]
        powers.append((-d, a, b+d, c))
    assert powers[12] == powers[0]
    data = []
    for i in range(8):
        # H at y_j+1/2 samples K at circular offset (i-4)/8.
        u = min((i-4) % 8, (4-i) % 8)
        a, b, c, d = [x+y for x, y in zip(powers[u], powers[12-u])]
        assert c == 0 and b == -2*d
        data.append((a, -d))
    return data


def compare(x, y):
    a, b = x[0]-y[0], x[1]-y[1]
    if not a and not b:
        return 0
    one = 10**12
    root = isqrt(3*one**2)
    values = [a*one+b*r for r in (root, root+1)]
    assert min(values) > 0 or max(values) < 0
    return 1 if values[0] > 0 else -1


def balanced(v):
    # Twice the sum at the eighth roots, by coordinates in 1, sqrt(2).
    return (2*v[0]-2*v[4], v[1]-v[3]-v[5]+v[7],
            2*v[2]-2*v[6], v[1]+v[3]-v[5]-v[7]) == (0, 0, 0, 0)


def evaluate(v, sites, lookup):
    result = None
    zeros = set()
    for k, j in enumerate(sites):
        a = sum(v[i]*lookup[(i-j) % 8][0] for i in sites)
        b = sum(v[i]*lookup[(i-j) % 8][1] for i in sites)
        if result is None or compare((a, b), result) < 0:
            result = a, b
        if (a, b) == (0, 0):
            zeros.add(k)
    sign = compare(result, (0, 0))
    touch = any((i+1) % len(sites) in zeros for i in zeros)
    real = sign >= 0 and not touch
    if v == (4, 0, 4, 0, 0, 0, 0, 0):
        assert zeros == {0, 1} and not real and sign == 0
    return result, (sign > 0, sign == 0, real, balanced(v))


def assignments(sites):
    for breaks in combinations(range(1, 8), len(sites)-1):
        values = [0]*8
        for i, a, b in zip(sites, (0,)+breaks, breaks+(8,)):
            values[i] = b-a
        yield tuple(values)


def designs(tests, info):
    data = read("designs.csv", "M total positive zero real balanced exact A B winners "
                "v0 v1 v2 v3 v4 v5 v6 v7", 8)
    lookup = reduced_table()
    count = 0
    tests["tie"] = False
    for M in range(1, 9):
        optimum = None
        total = [0]*6
        winners = []
        for sites in combinations(range(8), M):
            _, exact = angular(sites, 8, Q(1), Q(0))
            for v in assignments(sites):
                value, flags = evaluate(v, sites, lookup)
                tests["tie"] |= flags[1] and flags[2]
                total = [s+x for s, x in zip(total, (1, *flags, exact))]
                if optimum is None or compare(value, optimum) > 0:
                    winners = []
                    optimum = value
                if value == optimum:
                    winners.append(v)
        assert total[0] == comb(8, M)*comb(7, M-1)
        count += total[0]
        if M > 1:
            tests["positive", M] = total[1] > 0
        if M in [2, 4, 8]:
            step = 8//M
            tests["equal", M] = len(winners) == step and all(
                v == v[step:]+v[:step] and max(v) == step for v in winners)
        if M == 3:
            seed = [2, 0, 3, 0, 0, 3, 0, 0]
            target = {tuple(seed[(i+j*s) % 8] for j in range(8))
                      for i in range(8) for s in [-1, 1]}
            tests["triple"] = len(winners) == 16 and set(winners) == target
        row = M, *total, *optimum, len(winners), *min(winners)
        assert next(data) == list(map(str, row)), row
        if info:
            print("423 menu", *row)
    assert count == 6435


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verbose = parser.parse_args().details
    tests = {}
    margins(tests, verbose)
    designs(tests, verbose)
    print("423 checked 64 margins and 6,435 designs in 8 groups")
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
