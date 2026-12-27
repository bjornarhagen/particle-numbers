"""347. Independent checks using slope changes and interval elimination."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


T = 2**176
SCALE = 20*T
NAMES = ["prime", "square", "switch", "blocks"]


def records(name, header):
    with Path(__file__).with_name(name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        for row in table:
            assert len(row) == len(header.split())
            yield row


def verify(pair, digit, denominator=1):
    lo, hi = pair
    assert digit*denominator <= 10**9*lo <= 10**9*hi < (digit+1)*denominator, (pair, digit)


def smaller(x, other):
    if x[1] < other[0]:
        return True
    assert x[0] >= other[1], ("Unresolved inequality", x, other)
    return False


def times(x, n):
    a, b = x
    return (n*a, n*b) if n >= 0 else (n*b, n*a)


def corners(x, y):
    vals = [u*v for u in x for v in y]
    return min(vals), max(vals)


def minus(x, y):
    return x[0]-y[1], x[1]-y[0]


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def magnitude(x):
    return max(0, x[0], -x[1]), max(-x[0], x[1])


def peak(pairs):
    return tuple(map(max, *pairs))


def gain_bounds(k):
    n = k*k*T*T
    lo = isqrt(n+T*T)
    hi = lo+(lo*lo < n+T*T)
    return (n//(hi+T), -(-n//(lo+T))), (T*T//(hi+k*T), -(-T*T//(lo+k*T)))


G, E = zip(*(gain_bounds(k) for k in range(514)))
SECOND = [minus(plus(G[abs(i-1)], G[i+1]), times(G[i], 2)) for i in range(513)]
FIVE_R = [minus(times(x, 5), times(y, 6)) for x, y in zip(E, SECOND)]


def sharp_bound():
    a, b, c, d, e = FIVE_R[:5]
    assert b[1] < 0 < a[0] and a[1] < c[0] and c[1] < d[0]
    assert 0 < e[0] <= e[1] < d[0]
    worst = plus(minus(a, times(b, 2)), times(d, 2))
    assert worst[1] < 2*T
    return worst


def labels(m, name):
    if name == "prime":
        composite = {x*y for x in range(2, m+2) for y in range(2, (m+1)//x+1)}
        return tuple(int(n not in composite) for n in range(2, m+2))
    if name == "square":
        return tuple(int(isqrt(n)**2 == n) for n in range(2, m+2))
    if name == "switch":
        return tuple(int(i >= m//2 and i % 2 == 0) for i in range(m))
    if name == "blocks":
        return tuple((i//2) % 2 for i in range(m))
    assert name == "parity"
    return tuple(i & 1 for i in range(m))


def pattern(bits):
    slopes = [x ^ y for x, y in zip(bits, bits[1:])]
    changes = {i: y-x for i, (x, y) in enumerate(zip(slopes, slopes[1:]), 1) if x != y}
    centers = list(changes)
    assert centers == [j for j in range(1, len(bits)-1) if bits[j-1] != bits[j+1]]
    for a, b in zip(centers, centers[1:]):
        assert changes[a] == -changes[b]
    coefficients = {}
    for j in range(len(bits)):
        c = 17*changes.get(j, 0)-6*(changes.get(j-1, 0)+changes.get(j+1, 0))
        if c:
            coefficients[j] = c
            assert abs(c) <= 29
    d = len(centers)
    one = sum(j+1 in changes for j in changes)
    two = sum(j+2 in changes and j+1 not in changes for j in changes)
    w = sum(map(abs, coefficients.values()))
    assert len(coefficients) == 3*d-2*(one+two)
    assert d <= w == 29*d-12*two
    assert d <= 2*min(sum(bits), len(bits)-sum(bits))
    return changes, coefficients, w


def controls(bits, d):
    a = bits[0]
    b = bits[1]-bits[0]
    fits = all((a+i*b-y) % 2 == 0 for i, y in enumerate(bits))
    assert fits == (d == 0)
    if not fits:
        assert any((x+z) % 2 for x, z in zip(bits, bits[2:]))
    for j, bit in enumerate(labels(len(bits), "blocks")):
        gap = (Q(j, 4)-Q(1, 8)-Q(bit, 2)) % 1
        assert min(gap, 1-gap) == Q(1, 8)


def observation(i, changes, coefficients):
    # Use the replacement residual, with the affine phase removed.
    error = (0, 0)
    base = 0
    for j, sign in changes.items():
        distance = abs(i-j)
        base += sign*(distance-1)
        error = plus(error, times(FIVE_R[distance], sign))
    base *= 5*T
    raw = plus((base, base), error)
    pos = neg = (0, 0)
    for j, c in coefficients.items():
        if c > 0:
            pos = plus(pos, times(G[abs(i-j)], c))
        else:
            neg = plus(neg, times(G[abs(i-j)], -c))
    separate = minus(pos, neg)
    assert max(raw[0], separate[0]) <= min(raw[1], separate[1])
    return error, raw, plus(pos, neg), (base, pos, neg)


def moved(data, factor, common):
    base, pos, neg = data
    endpoints = []
    for t in (-1, 1):
        gap = minus(times(pos, factor+t), times(neg, factor+(t if common else -t)))
        endpoints.append(magnitude(minus(gap, (factor*base,)*2)))
    worst = peak(endpoints)
    assert 2*worst[1] < SCALE*factor
    return smaller(worst, (SCALE*factor//8,)*2)


def threshold(values, errors):
    # Minimize remaining allowance divided by size, allowing size zero.
    lower = []
    upper = []
    for (lo, hi), (x, y) in zip(values, errors):
        if hi > 0:
            lower.append(Q(SCALE//8-y, hi))
        if lo > 0:
            upper.append(Q(SCALE//8-x, lo))
    assert lower and upper and min(lower) > 0
    return min(lower), min(upper)


def evaluate(bits, data, stress=False):
    changes, cs, weight = pattern(bits)
    d = len(changes)
    m = len(bits)
    controls(bits, d)
    assert data[:3] == [d, len(cs), weight]
    observations = [observation(i, changes, cs) for i in range(m)]
    deviations = [magnitude(v[0]) for v in observations]
    a = [v[2] for v in observations]
    b = [magnitude(v[1]) for v in observations]
    assert 10*peak(deviations)[1] < SCALE
    assert 20*peak(b)[1] <= (5*m+2)*SCALE
    verify(peak(deviations), data[3], SCALE)
    if not stress:
        verify(peak(a), data[4], SCALE)
    if changes == {1: 1, 3: -1, 4: 1, 5: -1, 7: 1} and m == 9:
        assert observations[4][0] == sharp_bound()
        verify(sharp_bound(), data[3], SCALE)
    if d:
        for size, factor in ((a, 100*m*d), (b, 20*m)):
            for s, err in zip(size, deviations):
                assert factor*(SCALE//8-err[1]) > s[1]
    return observations, deviations, a, b


def check_words(details, misses):
    rows = records("labels.csv", "m word D lanes W20 error9 A9")
    last = -1
    witness = False
    for m in range(3, 10):
        errors = []
        full = False
        for bits in product((0, 1), repeat=m):
            row = next(rows)
            assert int(row[0]) == m and row[1] == "".join(map(str, bits))
            data = list(map(int, row[2:]))
            evaluate(bits, data)
            if m == 9 and pattern(bits)[0] == {1: 1, 3: -1, 4: 1, 5: -1, 7: 1}:
                witness = True
            errors.append(data[3])
            if data[2] == 29*(m-2):
                assert data[0] == m-2
                full = True
        assert full
        top = max(errors)
        winners = errors.count(top)
        if details:
            print("Length", m, "maximum error9", top, "words", winners)
        if m > 3 and top <= last:
            misses.append(f"m={m} maximum rounded error did not increase")
        if m == 9:
            verify(sharp_bound(), top, SCALE)
            if winners != 4:
                misses.append(f"m=9 had {winners} words with greatest rounded error")
        last = top
    assert witness and next(rows, None) is None


def windows(bits, observations):
    k = 18
    delta = Q(1, 10)
    wide = (delta+Q(1, 4))/2
    assert 4*wide/(k//3) < Q(1, 2)-2*wide
    for i in range(k, len(bits)-k):
        if not bits[i] or i+2-k <= 3:
            continue
        for q in (2, 3):
            positions = [j for j in range(i-k, i+k+1) if (j+2) % q == 0]
            assert len(positions)-1 >= k//3 and not any(bits[j] for j in positions)
        amount = 0
        for j in range(i-k+1, i+k):
            change = minus(plus(observations[j+1][1], observations[j-1][1]),
                           times(observations[j][1], 2))
            amount += magnitude(change)[0]
        assert Q(amount, SCALE) > (wide-delta)/k


def check_stress(details, misses):
    rows = records("stress.csv", "m list S D lanes W20 error9 independent9 common9")
    for m in (16, 32, 64, 128, 256, 512):
        for name in NAMES:
            bits = labels(m, name)
            row = next(rows)
            assert int(row[0]) == m and row[1] == name and int(row[2]) == sum(bits)
            values = list(map(int, row[3:]))
            d, _, w, _, independent, shared = values
            assert d > 0
            obs, err, a, b = evaluate(bits, values, stress=True)
            assert a[0][0]+a[-1][0] >= (m-3)*w*T
            one = threshold(a, err)
            two = threshold(b, err)
            assert one[1] <= two[0]
            verify(times(one, m*d), independent)
            verify(times(two, m), shared)
            if name == "switch":
                assert d == 1 and 40*peak(b)[0]*(1+w) >= (m//2-1)*SCALE
            if name == "prime":
                assert sum(bits)-4 <= d <= 2*sum(bits)
                windows(bits, obs)
            for mode, factor, limit, expected in (
                    ("independent", 8*m*d, one, name in ("switch", "square")),
                    ("common", 2*m, two, name != "prime")):
                tests = [moved(item[3], factor, mode == "common") for item in obs]
                result = all(tests)
                assert smaller((Q(1, factor),)*2, limit) == result
                if result != expected:
                    misses.append(f"m={m} {name} {mode} clocks passed = {result}")
            if details:
                print(*row)
    assert next(rows, None) is None


def eliminate(rhs):
    n = len(rhs)
    if not any(rhs):
        return [(0, 0)]*n
    # Eliminate on 2H. Every pivot must be nonzero.
    matrix = [[sum(SECOND[abs(i-j)])//2 for j in range(n)]+[2*r]
              for i, r in enumerate(rhs)]
    for j in range(n):
        row = matrix[j]
        assert row[j] > 0
        for i in range(j+1, n):
            ratio = matrix[i][j]*T//row[j]
            for p in range(j+1, n+1):
                matrix[i][p] -= ratio*row[p]//T
    x = [0]*n
    for i in range(n-1, -1, -1):
        row = matrix[i]
        x[i] = (row[-1]*T-sum(row[j]*x[j] for j in range(i+1, n)))//row[i]
    worst = 0
    for i in range(n):
        residual = (-2*rhs[i]*T,)*2
        for j in range(n):
            residual = plus(residual, times(SECOND[abs(i-j)], x[j]))
        worst = max(worst, magnitude(residual)[1])
    pad = (20*n*worst+2*T-1)//(2*T)
    assert pad*10**20 < T
    return [(v-pad, v+pad) for v in x]


def evaluate_field(coefficients, first, m):
    gains = []
    for i in range(m):
        value = (0, 0)
        for j, c in enumerate(coefficients, start=first):
            value = plus(value, corners(c, G[abs(j-i)]))
        gains.append(value)
    return gains


def expenses(coefficients, digits, unit, d, w_limit, c_limit):
    sizes = [magnitude(c) for c in coefficients]
    w = tuple(map(sum, zip(*sizes)))
    top = peak(sizes)
    assert 4*w[0] >= d*unit and w[1] <= w_limit*unit
    assert top[1] <= c_limit*unit
    verify(w, digits[0], unit)
    verify(top, digits[1], unit)
    return Q(w[0], unit), Q(w[1], unit)


def fits(interval, target, unit):
    assert interval[0] <= target <= interval[1]
    assert (interval[1]-interval[0])*10**12 < unit


def check_exact(details, misses):
    rows = records("exact.csv", "m list D W20 lift9 lift_max9 B9 direct9 direct_max9")
    for m in (8, 16, 32, 64):
        for name in NAMES+["parity"]:
            bits = labels(m, name)
            changes, _, w20 = pattern(bits)
            row = next(rows)
            assert int(row[0]) == m and row[1] == name
            d, weight, w1, c1, b1, w2, c2 = map(int, row[2:])
            assert weight == w20 and d == len(changes)

            trial = eliminate([changes.get(i, 0)*T//4 for i in range(1, m-1)])
            first = expenses(trial, (w1, c1), T, d, 225*d, 225)
            field = evaluate_field(trial, 1, m)
            verify(peak([magnitude(g) for g in field]), b1, T*T)
            flips = [x ^ y for x, y in zip(bits, bits[1:])]
            lift = [(bits[0]+sum(flips[:i]))*T*T//2 for i in range(m)]
            offset = minus((lift[0],)*2, field[0])
            slope = minus(minus((lift[1],)*2, field[1]), offset)
            for i, pair in enumerate(field):
                fits(plus(plus(offset, times(slope, i)), pair), lift[i], T*T)

            z = eliminate([bit*T//2 for bit in bits])
            weights = []
            for j in range(-1, m+1):
                total = (0, 0)
                for k, factor in ((j-1, 1), (j, -2), (j+1, 1)):
                    if 0 <= k < m:
                        total = plus(total, times(z[k], factor))
                weights.append(total)
            second = expenses(weights, (w2, c2), 2*T, d, 900*sum(bits), 900)
            raw = evaluate_field(weights, -1, m)
            for i, val in enumerate(raw):
                fits(val, bits[i]*T*T, 2*T*T)
            for error, safe in ((Q(1, 5), True), (Q(1, 4), False)):
                biggest = max(abs(Q(bit, 2)*(1+sign*error)-Q(bit, 2))
                              for bit in bits for sign in (-1, 1))
                assert (biggest < Q(1, 8)) == safe

            if d and not smaller((Q(w20, 20),)*2, first):
                misses.append(f"m={m} {name} exact lift no dearer than three shifts")
            if name == "blocks" and not smaller(second, first):
                misses.append(f"m={m} blocks direct fit did not cost less")
            if name == "switch" and not smaller(first, second):
                misses.append(f"m={m} switch direct fit did not cost more")
            if name == "parity":
                assert first == (0, 0) and second[0] > 0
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
    check_words(args.details, misses)
    check_stress(args.details, misses)
    check_exact(args.details, misses)
    print("347 checked 1016 short words, 24 timing tests and 20 exact comparisons")
    for miss in misses:
        print("Miss", miss)
    if not misses:
        print("All predictions held")
