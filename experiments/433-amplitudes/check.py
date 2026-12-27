"""Independent angular and power bounds from every neighbor product."""

import argparse
import csv
from fractions import Fraction
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**72
ONE = UNIT, UNIT
SAVE = 10**12


def data(name, fields, length):
    with (BASE/name).open(encoding="ascii", newline="") as stream:
        rows = list(csv.reader(stream))
    assert rows[0] == fields.split() and len(rows) == length+1
    entries = []
    for line in rows[1:]:
        assert len(line) == len(rows[0])
        row = tuple(map(int, line))
        assert line == list(map(str, row))
        entries.append(row)
    return iter(entries)


def rational(p, q=1):
    assert q > 0
    return p*UNIT//q, -(-p*UNIT//q)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def diff(x, y):
    return x[0]-y[1], x[1]-y[0]


def scale(x, n, d=1):
    assert d > 0
    a, b = n*x[0], n*x[1]
    return min(a, b)//d, -(-max(a, b)//d)


def mul(x, y):
    values = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(values)//UNIT, -(-max(values)//UNIT)


def div(x, y):
    assert y[0] > 0
    lo = min(x[0]*UNIT//d for d in y)
    hi = max(-(-x[1]*UNIT//d) for d in y)
    return lo, hi


def sq(x):
    return mul(x, x)


def root(x):
    a = isqrt(x[0]*UNIT)
    b = isqrt(x[1]*UNIT)+1
    assert 0 < a*a <= x[0]*UNIT <= x[1]*UNIT < b*b
    return a, b


def agree(x, y):
    assert max(x[0], y[0]) <= min(x[1], y[1])


def check_tick(value, enclosure, mode=0):
    # mode -1 for floor and +1 for ceiling.
    target = (2*value-mode)*UNIT
    x, y = enclosure
    assert target-UNIT < 2*x*SAVE <= 2*y*SAVE < target+UNIT, (value, x, y)


def pi_bounds():
    result = error = Fraction(0)
    for q in (2, 3):
        term = Fraction(4, q)
        for k in range(128):
            result += term/(2*k+1)
            term /= -q*q
        error += term/257
    return floor(result*UNIT), ceil((result+error)*UNIT)


PI = pi_bounds()
assert 3*UNIT < PI[0] < PI[1] < 4*UNIT


def functions(arg, hyper=False):
    """Paired sine and cosine, or their hyperbolic counterparts."""
    doublings = 0
    if hyper:
        while arg[1] > UNIT:
            arg = scale(arg, 1, 2)
            doublings += 1
    assert 0 <= arg[0] <= arg[1] <= 2*UNIT
    z2 = sq(arg)

    def series(odd):
        term = arg if odd else ONE
        running = term
        for j in range(1, 33):
            n = 2*j+odd
            term = scale(mul(z2, term), 1 if hyper else -1, n*(n-1))
            if j < 32:
                running = add(running, term)
        assert term[0] >= 0
        last = add(running, scale(term, 2 if hyper else 1))
        return running[0], last[1]

    s, c = series(1), series(0)
    for _ in range(doublings):
        s, c = scale(mul(s, c), 2), add(sq(c), sq(s))
    return s, c


def test_profile(row):
    key, tick, k12, d12, speed12, lo12, hi12 = row
    y = rational(key, 8)
    sy, cy = functions(y, True)

    def sign(x):
        sx, cx = functions(x)
        z = diff(mul(mul(x, sx), cy), mul(mul(y, sy), cx))
        assert z[0] > 0 or z[1] < 0
        return 1 if z[0] > 0 else -1

    left = rational(tick, 10**20)[0]
    right = rational(tick+1, 10**20)[1]
    assert 0 < left < right < 3*UNIT//2
    assert sign((0, 0)) == sign((left, left)) == -1
    assert sign(rational(3, 2)) == sign((right, right)) == 1
    while right-left > UNIT//10**52:
        mid = (left+right)//2
        if sign((mid, mid)) < 0:
            left = mid
        else:
            right = mid
    x = left, right
    sx, cx = functions(x)
    A = div(add(rational(1, 4), div(mul(sx, cx), scale(x, 4))), sq(cx))
    B = div(add(rational(1, 4), div(mul(sy, cy), scale(y, 4))), sq(cy))
    C = scale(diff(mul(sq(x), A), mul(sq(y), B)), 16)
    total = add(A, B)
    K = root(div(C, total))
    D = diff(ONE, scale(div(B, total), 2))
    tau = div(rational(1, 8), add(sq(x), sq(y)))
    lam = diff(ONE, scale(mul(sq(x), tau), 16))
    D2 = add(lam, mul(tau, sq(K)))
    agree(D, D2)
    check_tick(d12, D2)
    low = div(ONE, mul(cy, root(total)))
    high = div(ONE, mul(cx, root(total)))
    assert K[0] > 0 and K[1] < 2*PI[0] and 0 < D[0] <= D[1] < UNIT
    assert 0 < low[0] <= low[1] < UNIT < high[0]
    if K[0] <= PI[1]:
        assert K[1] < PI[0] and add(low, div(K, PI))[0] > UNIT
    for tick, value in zip((k12, d12, speed12, lo12, hi12),
                           (K, D, div(ONE, scale(D, 2)), low, high)):
        check_tick(tick, value)
    return K, D, x, y, high, low


def quarter(phase, amplitude, m, hyper):
    previous = amplitude
    total = (0, 0)
    for i in range(1, m+1):
        _, c = functions(scale(phase, i, m), hyper)
        current = mul(amplitude, c)
        total = add(total, mul(previous, current))
        previous = current
    return scale(total, 1, 2*m), previous


def test_grid(row, profile):
    key, M, J, b12, d12, bias, lower, upper, norm, exact, noisy = row
    m = M*M
    assert J == 4*m and m >= 4
    K, D, x, y, high, low = profile
    bright, center1 = quarter(x, high, m, False)
    dim, center2 = quarter(y, low, m, True)
    agree(center1, center2)
    assert bright[0] > dim[1] and dim[0] > 0
    S, H = add(bright, dim), diff(bright, dim)
    for err in (diff(S, ONE), diff(H, D)):
        assert max(map(abs, err))*J < 2*K[0]
    check_tick(b12, bright)
    check_tick(d12, dim)
    check_tick(bias, div(H, S))

    beta = scale(PI, 1, J)
    s1, c1 = functions(beta)
    s3, c3 = functions(scale(beta, 3))
    _, cosine = functions(scale(beta, 2))
    # Midpoint coordinates for counts 3 (+ on bright) and 4 (- on bright).
    r1 = add(mul(bright, c1), mul(dim, c3))
    r2 = add(mul(dim, c3), mul(bright, c1))
    i1 = diff(mul(bright, s1), mul(dim, s3))
    i2 = diff(mul(dim, s3), mul(bright, s1))
    agree(r1, r2)
    agree(i1, scale(i2, -1))
    assert mul(S, s1)[0] > 0
    U = scale(i2, J)
    check_tick(upper, U, 1)
    normalized = scale(mul(s1, cosine), J)
    assert normalized[0] > UNIT
    check_tick(norm, normalized)

    v = scale(beta, 3)
    remainder = scale(mul(sq(v), v), J, 6)
    assert diff(PI, remainder)[0] > UNIT
    extra = scale(K, 2, J)
    bound = diff(PI, add(scale(mul(PI, D), 2), scale(mul(PI, extra), 3)))
    L = diff(bound, mul(remainder, add(ONE, extra)))
    check_tick(lower, L, -1)
    assert L[1] < U[0]
    for threshold, flag in [(0, exact), (SAVE, noisy)]:
        if threshold < lower:
            assert flag == 1
        elif threshold > upper:
            assert flag == -1
        else:
            assert flag == 0


def audit(details):
    profiles = data("profiles.csv", "y8 x20 K12 D12 speed12 min12 max12", 16)
    limits = data("limits.csv", "y8 M J bright12 dim12 bias12 lower12 upper12 "
                  "norm12 exact noisy", 64)
    prev_K = prev_D = (0, 0)
    below = []
    misses = []
    for y in (1, 2, 4, 6, 8, 10, 12, 14, 16, 20, 24, 32, 48, 64, 96, 128):
        source = next(profiles)
        assert source[0] == y
        profile = test_profile(source)
        assert prev_K[1] < profile[0][0] and prev_D[1] < profile[1][0]
        prev_K, prev_D = profile[:2]
        if source[4] < SAVE:
            below.append(y)
        if y == 128 and not 0 < source[5] < 10**6:
            misses.append("minimum")
        if details:
            print("433 profile", *source)
        last = None
        for M in [4, 7, 10, 16]:
            line = next(limits)
            assert line[:2] == (y, M)
            test_grid(line, profile)
            if details:
                print("433 limits", *line)
            width = line[7]-line[6]
            if last is not None and width >= last:
                misses.append(("gap", y, M))
            last = width
            error = line[5]-source[3]
            if (y < 20 and error >= 0) or (y >= 20 and error <= 0):
                misses.append(("grid bias", y, M))
            for e in (0, 1):
                if y >= (10, 8)[e] and line[9+e] != -1:
                    misses.append(("raw failure", y, M, e))
                if y <= (8, 6)[e] and M >= 10 and line[9+e] != 1:
                    misses.append(("raw success", y, M, e))
    if min(below, default=0) != 10:
        misses.append("first speed below one")
    assert next(profiles, None) is None and next(limits, None) is None
    print("433 checked 16 profiles and 64 grids")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
