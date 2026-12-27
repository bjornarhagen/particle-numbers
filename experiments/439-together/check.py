"""Check root brackets and site separations by a second interval calculation."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 1 << 300
ONE = S, S
ZERO = 0, 0
DEGREE = 1 << 64
TICK = 10**18
ARC = 10**24


def data(name, header, length):
    with (ROOT/name).open(encoding="ascii", newline="") as stream:
        rows = list(csv.reader(stream))
    assert rows[0] == header.split() and len(rows) == length+1
    output = []
    for row in rows[1:]:
        line = tuple(map(int, row))
        assert list(map(str, line)) == row and len(row) == len(rows[0])
        output.append(line)
    return iter(output)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def neg(x):
    return -x[1], -x[0]


def scale(x, p, q=1):
    assert q > 0
    a, b = x[0]*p, x[1]*p
    return min(a, b)//q, -(-max(a, b)//q)


def factor(x, q):
    return scale(x, q.numerator, q.denominator)


def times(x, y):
    corners = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(corners)//S, -(-max(corners)//S)


def divide(x, y):
    assert y[0] > 0
    return times(x, (S*S//y[1], -(-S*S//y[0])))


def agree(x, y):
    assert x[0] <= y[1] and y[0] <= x[1]


def pi():
    total = remainder = Q(0)
    for k in (2, 3):
        term = Q(4, k)
        for i in range(128):
            total += term/(2*i+1)
            term /= -k*k
        remainder += term/257
    return floor(total*S), ceil((total+remainder)*S)


PI = pi()
assert 3*S < PI[0] <= PI[1] < 4*S


@lru_cache(None)
def direction(q):
    """Cosine and sine at pi*q by smaller angles and repeated doubling."""
    if q < 0:
        x, y = direction(-q)
        return x, neg(y)
    x = factor(PI, q)
    count = 0
    while x[1] > S:
        x = scale(x, 1, 2)
        count += 1
    square = times(x, x)

    def series(parity):
        value = step = x if parity else ONE
        for i in range(1, 41):
            j = 2*i+parity
            step = scale(times(step, square), -1, j*(j-1))
            if i < 40:
                value = add(value, step)
        assert step[0] >= 0
        return value[0], value[1]+step[1]

    c, s = series(0), series(1)
    for _ in range(count):
        c, s = sub(times(c, c), times(s, s)), scale(times(c, s), 2)
    return c, s


def power(distance, width, epsilon):
    v2 = ZERO
    if abs(2*distance) < width:
        co = direction(2*distance/width)[0]
        v2 = factor(add(ONE, co), 1/width)
    return factor(add(v2, factor(ONE, epsilon**2)), 1/(1+epsilon**2))


def tick(value, x, size):
    low, high = 2*x[0]*TICK, 2*x[1]*TICK
    assert (2*value-1)*S*size < low <= high < (2*value+1)*S*size


def measure(size, b, total_tick, difference_tick):
    eps = Q(1, 10**b)
    radius = 1-Q(size-(ceil(Q(size, 3))-2), size-2)
    assert 64*eps < radius*(radius+Q(1, size))
    width = Q(size-2, size)
    lengths = []
    for i in range(size):
        p = power(Q((i-1) % size-size//2, size), width, eps)
        a, z = isqrt(p[0]*S), isqrt(p[1]*S)+1
        assert 0 < a*a <= p[0]*S <= p[1]*S < z*z
        lengths.append((a, z))
    weights = [times(x, lengths[(i+1) % size]) for i, x in enumerate(lengths)]
    halves = []
    for side in (1, -1):
        bright = dark = ZERO
        for distance in range(size//2):
            i = (1+size//2+side*distance-(side < 0)) % size
            if distance < size//4:
                bright = add(bright, weights[i])
            else:
                dark = add(dark, weights[i])
        halves.append((bright, dark))
    for lhs, rhs in zip(*halves):
        agree(lhs, rhs)
    bright, dark = [add(x, y) for x, y in zip(*halves)]
    total, difference = add(bright, dark), sub(bright, dark)
    assert 984*S*size < 1000*total[0] <= 1000*total[1] < 1016*S*size
    assert 100*difference[0] > 58*S*size
    tick(total_tick, total, size)
    tick(difference_tick, difference, size)
    changed = [weights[i] for i in range(-1, 3)]
    assert len(changed)*25 <= size
    for x, y in zip(changed, changed[::-1]):
        agree(x, y)
        assert 200*x[1] < 3*S
        dark = sub(dark, x)
    assert dark[0] > 0
    return (bright, dark, changed), (scale(ONE, size//2), scale(ONE, size//2-4), [ONE]*4)


def check_means(row):
    size, b, s, e, steady, angle, speed = row
    modes = measure(size, b, s, e)
    offset = Q(-1, size)
    co, sn = direction(offset)

    def sums(t):
        z = Q(t, DEGREE)
        increments = [z/2]*3+[-3*z/2]
        turns = []
        for step in increments:
            psi = step+offset
            c, s = direction(psi)
            other_c, other_s = direction(-psi)
            agree(c, other_c)
            agree(s, neg(other_s))
            turns.append((c, s))
        out = []
        for bright, dark, changes in modes:
            x = times(sub(bright, dark), co)
            y = times(add(bright, dark), sn)
            for (c, s), weight in zip(turns, changes):
                x = sub(x, times(c, weight))
                y = add(y, times(s, weight))
            out.append((x, y))
        return out

    def shifted(x, y, c):
        u, v = direction(2*c/size)
        return add(times(u, y), times(v, x))

    def sign(t):
        (x, y), (u, v) = sums(t)
        assert x[0] > 0 > y[1] and shifted(x, y, Q(49, 50))[0] > 0
        indicator = sub(v, times(u, divide(y, x)))
        assert indicator[0] > 0 or indicator[1] < 0
        return 1 if indicator[0] > 0 else -1

    assert 0 <= angle < DEGREE and sign(0) == -1 and sign(DEGREE) == 1
    for depth in range(1, 65):
        width = DEGREE >> depth
        lo = (angle//width)*width
        assert sign(lo) == -1 and sign(lo+width) == 1
    for t, value in [(0, steady), (angle, speed)]:
        assert 0 < value < 98*TICK//100
        x, y = sums(t)[0]
        assert shifted(x, y, Q(value, TICK))[1] < 0
        assert shifted(x, y, Q(value+1, TICK))[0] > 0
    assert TICK < 20*DEGREE


def smoothed(s, d, radius):
    def value(t):
        lap = floor(t)
        return lap+min((t-lap)/d, 1)

    left = s-radius
    area = Q(0)
    for right in (0, d, 1, s+radius):
        if left < right <= s+radius:
            area += (value(left)+value(right))*(right-left)/2
            left = right
    assert left == s+radius
    return area/(2*radius)


def check_pair(size, D, K, g, p, peak, upper, opposite):
    d = Q(D, size)
    eps = Q(1, 1 << 60)
    radius = eps/20
    nu = max(64*p, 8*eps)
    width = (1-d+Q(2, size))/(1-g)
    assert Q(2, 3) <= width < 1 and width*K >= 1 and radius*size < 1
    edge = (width+d-1)/2
    assert 2*edge <= d and 8*eps <= nu
    # The center of the sine arch is a half lap from the middle of the gap.
    middle = (1+d)/2
    squares = []
    vanished = 0
    for i in range(size):
        s = Q(i, size)
        change = smoothed(s, d, radius)
        assert 0 <= change <= 1
        vanished += int(change == Q(1, 2))
        offset = (s-middle+Q(1, 2)) % 1-Q(1, 2)
        r2 = power(offset, width, eps)
        assert r2[0] > 0
        cosine = direction(2*change)[0]
        squares.append(scale(times(r2, sub(ONE, cosine)), 1, 2))
    assert vanished == opposite and 0 <= peak <= D-peak
    for i in range(D+1):
        agree(squares[i], squares[D-i])
    best = squares[peak]
    for i, pair in enumerate(squares):
        if i != peak and i != D-peak:
            assert pair[1] < best[0]
    assert upper > 0 and (upper-1)**2*S < best[0]*ARC**2 <= best[1]*ARC**2 < upper**2*S
    assert best[1] < S*(2*eps+45*p)**2 and best[1] < S*(nu-eps/8)**2


def arc_case(row):
    size, k, D, kn, kd, safe, lost, peak, upper, opposite = row
    assert D == ceil(Q(size, 3)) and 0 <= 3*D-size <= 2
    critical = Q(size, size+2-D)
    K = [Q(0), Q(size, size-2), critical*Q(7, 8),
         critical*Q(size-1, size), critical*Q(size**2-1, size**2),
         critical, critical*Q(size+1, size)][k]
    assert (kn, kd) == (K.numerator, K.denominator)
    g = max(Q(0), 1-K/critical)
    p = g*(g+Q(1, size))
    assert 32*safe <= ARC*p < 32*(safe+1)
    candidates = [0]
    if g > 0:
        for h in range(1, size+1):
            if g/4+p/32+K*h/size > 1:
                candidates.append(size+2-h)
        assert 4*(size-3*lost) >= size*g+1
    assert lost == max(candidates)
    if k >= 2:
        check_pair(size, D, K, g, p, peak, upper, opposite)
    else:
        assert (peak, upper, opposite) == (-1, 0, 0)
    return p


def audit(details):
    pair_rows = data("means.csv", "J b S18 E18 c018 z64 c18", 12)
    arc_rows = data("arcs.csv", "J k D kn kd safe24 lost peak half24 opposite", 42)
    last = {}
    misses = []

    def test(tag, ok):
        if not ok:
            misses.append(tag)

    for m in (10, 12, 16, 20, 24, 32):
        size = 4*m*m
        for b in [3, 9]:
            row = next(pair_rows)
            assert row[:2] == (size, b)
            check_means(row)
            if details:
                print("439 means", *row)
            original, z, c = row[-3:]
            left, right = Q(z, DEGREE), Q(z+1, DEGREE)
            low, high = Q(c-1, TICK), Q(c+2, TICK)
            test(("angle", size, b), Q(18, 25) < left < right < Q(3, 4))
            test(("speed", size, b), Q(77, 100) < low < high < Q(79, 100))
            test(("smaller", size, b), high < Q(original, TICK))
            if b in last:
                test(("rotation up", size, b), left > last[b][0])
                test(("speed up", size, b), low > last[b][1])
            last[b] = right, high
        for k in range(7):
            row = next(arc_rows)
            assert row[:2] == (size, k)
            p = arc_case(row)
            if details:
                print("439 arcs", *row)
            D, lost, peak, bound, opposite = row[2], *row[6:]
            if k == 1:
                test(("length", size, k), lost < Q(size, 10))
            elif k >= 2:
                test(("opposite", size, k), opposite == 1)
                if k < 5:
                    low, high = [(2, 4), (11, 14), (24, 27)][k-2]
                    test(("ratio", size, k), low < Q(bound-1, ARC)/p < Q(bound, ARC)/p < high)
                if k in [3, 4]:
                    test(("peak", size, k), peak == 1)
                    test(("length", size, k), D == lost+1)
                if k > 4:
                    test(("peak", size, k), peak == D//2)
    assert next(arc_rows, None) is None and next(pair_rows, None) is None
    print("439 checked 12 pairs and 42 arcs")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
