"""348. Compare calibrated arrows using square roots, angular gaps and sine squares."""
import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 1 << 224
RANGES = (16, 64, 256, 1024, 4096)


def root(x):
    value = x*UNIT**2
    k = isqrt(floor(value))
    return Q(k, UNIT), Q(k+(k*k != value), UNIT)


def atan(d):
    a = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(128))
    return a, a+Q(1, 257*d**257)


def pi():
    a, b = atan(5)
    c, d = atan(239)
    return floor((16*a-4*d)*UNIT), ceil((16*b-4*c)*UNIT)


PI = pi()


def sine(angles):
    """Enclose sin(π times angle) on the grid, rounding each Taylor term out."""
    x = floor(angles[0]*PI[0])
    y = ceil(angles[1]*PI[1])
    lo = small = x
    hi = large = y
    x2, y2 = x*x, y*y
    for j in range(1, 33):
        den = 2*j*(2*j+1)*UNIT**2
        small = small*x2//den
        large = (large*y2+den-1)//den
        if j % 2:
            lo -= large
            hi -= small
        else:
            if j < 32:
                lo += small
            hi += large
    assert 0 < lo <= hi
    return lo, hi


def reference(alpha, n, radius, t):
    a, b = root(n*n+radius*radius)
    low, high = 2*t*radius*(a-radius), 2*t*radius*(b-radius)
    assert low <= alpha[1] and high >= alpha[0] and high-low <= Q(2, UNIT)


def parameters(h):
    d = h*h+4
    gap = 4 if h == 1 else min(4, h)
    l, r = root(d)
    alpha = (l-h)/2, (r-h)/2
    reference(alpha, 1, Q(h, 2), Q(1, h))
    if h in (1, 2):
        reference(alpha, 2//h, Q(1), Q(h, 4))
    return d, gap, alpha, ((gap+1)/r, (gap+1)/l)


def less(a, b):
    if a[1] < b[0]:
        return True
    if a[0] > b[1]:
        return False
    raise ArithmeticError("Open comparison between angle intervals")


def margin(u, v, c, target, a, b):
    """Evaluate the first tie, including the cap of half a turn on distances."""
    if target:
        gap = (c[0]*v[0]-u[1], c[1]*v[1]-u[0])
        clip = (max(Q(0), v[0]-1/(2*c[0]))/b[1], max(Q(0), v[1]-1/(2*c[1]))/b[0])
    else:
        gap = (u[0]-c[1]*v[1], u[1]-c[0]*v[0])
        clip = (max(Q(0), u[0]-c[1]/2)/a, max(Q(0), u[1]-c[0]/2)/a)
    assert gap[0] > 0
    return (max(clip[0], gap[0]/(a+c[1]*b[1])),
            max(clip[1], gap[1]/(a+c[0]*b[0])))


def observe(h, settings, n, target):
    d, gap, alpha, c = settings
    left, right = n*alpha[0], n*alpha[1]
    m = floor(left+Q(1, 2))
    assert m == floor(right+Q(1, 2)) and (m < left or m > right)
    u = tuple(sorted([abs(left-m), abs(right-m)]))
    low, high = root(1+n*n)
    v = (low-n, high-n)
    speed = (2*(low-1), 2*(high-1))
    k = abs(m*m+h*m*n-n*n)
    assert (k == 1 if target else k >= gap)
    assert less(u, (c[0]*v[0], c[1]*v[1])) == target
    if h == 1:
        twice = 2*v[0], 2*v[1]
        assert less(u, twice) == target
        if n == 2:
            # nα−1 = √5−2 = v.
            assert m == 1 and u == v
        else:
            assert less(u, v) == target
        whole = (1-twice[1], 1-twice[0]) if n == 1 else twice
        assert less(u, whole) == (target and n != 1)
    angular = margin(u, v, c, target, 1, (Q(1), Q(1)))
    setup = margin(u, v, c, target, n, speed)
    x, y = sine(u)
    z, w = sine(v)
    lo = Q(4*(100*z*z-9*d*y*y), UNIT**2)
    hi = Q(4*(100*w*w-9*d*x*x), UNIT**2)
    light = (lo, hi) if target else (-hi, -lo)
    assert min(angular[0], setup[0], light[0]) > 0
    return (n, m, k, int(target), u, v, angular, setup, light)


def scaled(interval, factor=1):
    lo, hi = (floor(x*factor*10**9) for x in interval)
    if lo != hi:
        raise ArithmeticError("Open billionth rounding")
    return lo


def targets(h, end):
    result = set()
    a, b = 0, 1
    while b <= end:
        result.add(b)
        a, b = b, a+h*b
    return result


def families(h, gap):
    for n in range(1, 17):
        yield "small", n, n
    for family, start in [("target", (1, 0)), ("next", (2, 0) if gap == 4 else (1, 1))]:
        n, m = start
        for j in range(1, 17):
            n, m = h*n+m, n
            if j % 4 == 0:
                yield family, j, n


def results(h, limits, examples):
    setting = parameters(h)
    cases = list(families(h, setting[1]))
    truth = targets(h, max(RANGES[-1], max(n for _, _, n in cases)))
    rows = [observe(h, setting, n, n in truth) for n in range(1, RANGES[-1]+1)]
    for cap in RANGES:
        scaled_minima, winners = [], []
        for column, factor in ((6, cap), (7, cap**2), (8, cap**2)):
            winner = min(rows[:cap], key=lambda row: row[column][1])
            if not all(other is winner or winner[column][1] < other[column][0]
                       for other in rows[:cap]):
                raise ArithmeticError(f"Open minimum at h={h}, M={cap}, column={column}")
            scaled_minima.append(scaled(winner[column], factor))
            winners.append(winner[0])
        limits.append((h, cap, sum(row[3] for row in rows[:cap]), *scaled_minima, *winners))
    for family, j, n in cases:
        row = rows[n-1] if n <= len(rows) else observe(h, setting, n, n in truth)
        if family != "small":
            assert row[2] == (1 if family == "target" else setting[1])
        outputs = [scaled(iv, f) for iv, f in zip(row[4:], (1, 1, n, n*n, n*n))]
        examples.append((h, family, j, *row[:4], *outputs))


def save(filename, header, rows, count):
    assert len(rows) == count
    with (HERE/filename).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def run():
    limits, examples = [], []
    for h in (1, 2, 3, 4, 8):
        results(h, limits, examples)
    save("limits.csv", "h M targets M_E M2_P M2_J n_E n_P n_J", limits, 25)
    save("examples.csv", "h family index n m K match u v n_E n2_P n2_J", examples, 120)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
