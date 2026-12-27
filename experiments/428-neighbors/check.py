"""428. Replay the boundary brackets and form neighbor products directly."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
U = 10**9
D = 10**45
NUMBERS = range(2, 101)
PRIMES = set(NUMBERS)-{i*j for i in NUMBERS for j in NUMBERS}


def read(name, headers, count):
    with (BASE/name).open(newline="") as stream:
        names, *rows = csv.reader(stream)
    assert names == headers.split() and len(rows) == count
    for row in rows:
        values = tuple(map(int, row))
        assert len(values) == len(names) and list(map(str, values)) == row
        yield values


def bound(a, b):
    assert a <= b
    return a*D//1, -(-b*D//1)


def fix(x):
    return bound(x, x)


def constant():
    lower, upper = F(0), F(0)
    for p in (2, 3):
        h = sum(F(4*(-1)**k, p**(2*k+1)*(2*k+1)) for k in range(128))
        lower += h
        upper += h+F(4, 257*p**257)
    return bound(lower, upper)


PI = constant()
ONE = D, D
ZERO = 0, 0


def opposite(x):
    return -x[1], -x[0]


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return add(x, opposite(y))


def mul(x, y):
    products = [a*b for a in x for b in y]
    return min(products)//D, -(-max(products)//D)


def scale(x, p, q=1):
    assert p >= 0 and q > 0
    return p*x[0]//q, -(-p*x[1]//q)


def overlaps(x, y):
    return x[0] <= y[1] and x[1] >= y[0]


def round9(x):
    lo, hi = ((v*U+D//2)//D for v in x)
    assert lo == hi
    return lo


def multiply(z, w):
    a, b = z
    x, y = w
    return sub(mul(a, x), mul(b, y)), add(mul(b, x), mul(a, y))


@lru_cache(maxsize=4096)
def phase(angle):
    # Argument given as a fraction of one full lap.
    q = angle % 1
    quadrant = (4*q)//1
    q -= F(quadrant, 4)
    if q == 0:
        c, s = ONE, ZERO
    else:
        x = scale(PI, 2*q.numerator, q.denominator)
        x2 = mul(x, x)

        def series(term, degree):
            total = ZERO
            for k in range(24):
                total = (sub if k % 2 else add)(total, term)
                term = scale(mul(x2, term), 1, (degree+1)*(degree+2))
                degree += 2
            return total[0], total[1]+term[1]

        c, s = series(ONE, 0), series(x, 1)
    for _ in range(quadrant):
        c, s = opposite(s), c
    return c, s


def means(j, k, t, rotation):
    # t, rotation are in laps. Use the two multiplicities exactly.
    left = phase(rotation-t)
    right = phase(rotation+k*t/(j-k))
    return tuple(scale(add(scale(x, k), scale(y, j-k)), 1, j)
                 for x, y in zip(left, right))


def candidate(j, k, t, beta):
    x, y = means(j, k, t, F(0))
    c, s = phase(beta)
    return sub(mul(s, x), mul(c, y))


def crossing(row, key, test):
    m, case = key
    n, j = m*m, 4*m*m
    p, k, tick = row[4:7]
    test(key, "indices", row[:4] == (m, n, j, case))
    test(key, "products", row[-2:] == (j, n*j))
    beta = F(1, 4*j if case == 1 else 2*j)
    eta = fix(F(1, j)) if case == 2 else ZERO
    test(key, "initial", phase(beta)[1][0] > eta[1])
    t0 = F(tick, j*U)
    t1 = F(tick+1, j*U)
    cap = F(1, 8) if m >= 7 else F(3, 16)
    test(key, "coarse interval", 0 < t0 < t1 < cap)
    test(key, "prime", p == max(x for x in PRIMES if x < n) and
         p % 2 == 1 and t1*j < p and p+1 <= n and p+1 not in PRIMES)
    r = j//3
    ratio = F(r, j-r)
    x = 2*cap*F(PI[0], D)
    y = 2*cap*F(PI[1], D)
    coarse = F(r, j)*((1-ratio**2)*x**3/6-y**5/120)
    test(key, "coarse bound", coarse > 2*beta*F(PI[1], D))
    low, high = [[candidate(j, i, t, beta) for i in range(1, j//2+1)]
                 for t in (t0, t1)]
    test(key, "bracket", min(x for x, _ in low) > eta[1] and high[k-1][1] < eta[0])
    test(key, "monotone", all(a[0] > b[1] for a, b in zip(low, high)))
    test(key, "single winner", all(b[0] > low[k-1][1]
                                   for i, b in enumerate(high, 1) if i != k))
    test(key, "interior partner", 0 < 2*k < j)
    for side, t, values in ((0, t0, low), (1, t1, high)):
        steps = [-t]*k+[k*t/(j-k)]*(j-k)
        test(key, "step list", sum(steps) == 0 and max(steps) < t and
             min(steps) == -t and all(abs(x) <= t for x in steps))
        first, u = means(j, k, t, -beta)
        second, v = means(j, k, -t, beta)
        test(key, "mirrors", first[0] > 0 and overlaps(first, second) and
             second[0] > 0 and overlaps(u, opposite(v)) and overlaps(v, values[k-1]))
        signed = scale(sub(v, u), 1, 2)
        if side:
            ok = signed[1] < eta[0] and u[0] > -eta[0] and v[1] < eta[0]
        else:
            ok = signed[0] > eta[1] and u[1] < -eta[1] and v[0] > eta[1]
        test(key, "crossing signs", ok)
    test(key, "scale", (50*U)**3*j*j < (100*tick)**3 < (68*U)**3*j*j, True)
    test(key, "step proportion", 3*k > j and 5*k < 2*j, True)
    if case == 0:
        test(key, "speed", tick > 10*U, True)
        if m == 10:
            test(key, "speed at 100", tick > 35*U, True)


def budgets(row, m, test):
    j = 4*m*m
    first, second, third = row[7:10]
    c, s = phase(F(1, j))
    sin_beta = phase(F(1, 2*j))[1]
    limit = mul(c, sin_beta)
    all_values = [candidate(j, i, F(1, j), F(1, 2*j)) for i in range(1, j//2+1)]
    test(m, "balanced endpoints", overlaps(limit, all_values[-1]) and
         min(x for x, y in all_values[:-1]) > limit[1] and j//2 > 0 and j % 2 == 0)
    a = scale(PI, 2, j)
    loss = scale(mul(a, a), 1, 2)
    tail = scale(mul(a, loss), 1, 3)
    half = isqrt(D**2//2)
    cosine = half, half+1
    gap = sub(mul(sub(a, loss), cosine), scale(tail, 2))
    plain = scale(mul(s, s), 1, 2)
    for b, radius in ((first, limit), (second, scale(gap, 1, 2)), (third, plain)):
        test(m, "adjacent errors", radius[0]*(2**b) > D > radius[1]*(2**(b-1)))
    test(m, "tilted precision", second-first in (0, 1), True)
    test(m, "plain precision", third-first >= 3, True)
    if m == 10:
        test(m, "precision at 100", (first, second, third) == (7, 8, 13), True)

    ranges = []
    for n in range(1, m*m+1):
        center, _ = phase(F(n, j))
        tilted, _ = phase(F(n, j)+F(1, 8))
        base = mul(tilted, sub(ONE, loss))
        if 8*n <= j:
            lower, upper = sub(base, tail), add(tilted, tail)
        else:
            lower, upper = sub(tilted, tail), add(base, tail)
        left = mul(c, c) if n == 1 else sub(center, loss)
        right = center if 4*n < j else add(center, tail)
        if ranges:
            y = ranges[-1][0][0][0]-upper[1]
            x = ranges[-1][1][0][0]-right[1]
            test((m, n), "tilted intervals", y > gap[1] and y*2**second > 2*D)
            test((m, n), "plain intervals", x*2**third > 2*D)
        ranges.append(((lower, upper), (left, right)))
    return ranges, cosine


def pulse(j):
    wave = []
    for k in range(j):
        c, s = phase(F(k, j))
        # (3W-1)/(3-W), after multiplying by the conjugate denominator.
        x = sub(scale(c, 10), scale(ONE, 6))
        y = scale(s, 8)
        denominator = sub(scale(ONE, 10), scale(c, 6))
        a, b = denominator
        assert a > 0
        inv = D*D//b, -(-D*D//a)
        wave.append((mul(x, inv), mul(y, inv)))
    u, v = ZERO, ZERO
    for k, (x, y) in enumerate(wave):
        c, s = multiply((x, opposite(y)), wave[(k+1) % j])
        u, v = add(u, c), add(v, s)
    return scale(u, 1, j), scale(v, 1, j)


def readings(rows, m, bits, ranges, cosine, test, details):
    j = 4*m*m
    for shape, signal in ((0, phase(F(1, j))), (1, pulse(j))):
        for n, (tilted, plain) in enumerate(ranges, 1):
            key = m, shape, n
            row = next(rows)
            x, y = multiply(signal, phase(F(n-1, j)))
            norm = add(mul(x, x), mul(y, y))
            test(key, "magnitude", norm[1] < D if shape else overlaps(norm, ONE))
            projection = mul(sub(x, y), cosine)
            side = multiply((x, y), phase(F(-n, j)))[1]
            # Compute both distances independently from the measured point.
            upper_side = multiply((x, y), phase(F(-2*n-1, 2*j)))[1]
            lower_side = multiply((x, y), phase(F(1-2*n, 2*j)))[1]
            margin = tuple(min(a, b) for a, b in zip(opposite(upper_side), lower_side))
            test(key, "complex decision", margin[0]*2**bits[0] > D)
            test(key, "tilted decision", tilted[0][1] < projection[0] and
                 projection[1] < tilted[1][0])
            high = x[1] < plain[1][0] if shape or 4*n == j else overlaps(x, plain[1])
            test(key, "plain decision", plain[0][1] < x[0] and high)
            fields = tuple(round9(v) for v in (x, y, projection, side, margin))
            test(key, "readings", row == (*key, int(n in PRIMES), *fields))
            if shape:
                test(key, "side sign", row[-2] < 0, True)
                test(key, "margin", row[-1]*j > 3*U, True)
            if details:
                print(*row)


def replay(test, details):
    limits = read("limits.csv", "M N J case p k delta9 complex_bits tilt_bits real_bits "
                  "products bank", 12)
    data = read("readings.csv", "M shape n prime real9 imag9 tilt9 side9 distance9", 458)
    for m in (4, 7, 8, 10):
        cases = [next(limits) for _ in range(3)]
        for i, row in enumerate(cases):
            crossing(row, (m, i), test)
            test((m, i), "common budgets", row[7:] == cases[0][7:])
            if details:
                print(*row)
        test(m, "order", cases[0][6] > cases[2][6] > cases[1][6], True)
        ranges, cosine = budgets(cases[0], m, test)
        readings(data, m, cases[0][7:10], ranges, cosine, test, details)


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

    replay(test, details)
    print("428 checked 12 distortion limits and 458 neighbor readings.")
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
