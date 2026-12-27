"""421. Verify the mean powers using matrix powers and direct phase sums."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent
COUNTS = range(2, 101)
PRIMES = set(COUNTS)-{a*b for a in COUNTS for b in COUNTS}
CONTROL = ((4, 11, 7, 15, 14), (7, 29, 14, 18, 16),
           (8, 37, 15, 19, 16), (10, 57, 21, 20, 17))
SCALE = 10**30


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        header, *data = csv.reader(stream)
    assert header == columns.split() and len(data) == count
    for row in data:
        values = tuple(map(int, row))
        assert len(values) == len(header) and row == list(map(str, values))
        yield values


def square(poly):
    out = [0]*(len(poly)*2-1)
    for a, x in enumerate(poly):
        for b, y in enumerate(poly):
            out[a+b] += x*y
    return out


def log_ceiling(n):
    exponent = 1
    while 2**exponent < n:
        exponent += 1
    assert 2**(exponent-1) < n <= 2**exponent
    return exponent


def prepare(m):
    n = m*m
    j = 4*n
    poly = [0]*(n+1)
    for a in range(-m, m+1):
        poly[a*a] += 1
    h = square(square(poly))
    length = 1+(n-1)//2
    for a in range(length):
        for b in range(length-a):
            h[2*(a+b)+1] -= 16
    h[1] += 32
    h[2] -= 24
    last = h.pop()
    h[0] += last
    assert len(h) == j and last == 16 and h[0] == 17 and h[1] == h[4] == 24
    t = log_ceiling(j)
    g = 8*j*min(2+(t+1)//2, 6+16*log_ceiling(t))
    p = sum(h)
    assert p == (2*m+1)**4-8*length*(length+1)+8
    assert 0 <= min(h) and max(h) <= min(p, g) and min(p, g) >= 2560
    return h, (p, g)


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]


def power(a, m):
    assert m >= 0
    indices = range(len(a))
    result = [[int(i == j) for j in indices] for i in indices]
    while m:
        if m % 2:
            result = multiply(result, a)
        m //= 2
        if m:
            a = multiply(a, a)
    return result


def polynomial(x, m, with_sum=False):
    (a, b), (c, d) = power([[2*x, -1], [1, 0]], m)
    value = F(a+d, 2)
    if with_sum:
        assert x > 1
        return value, (a-c-1)/(2*(x-1))
    return value


def pi_interval():
    lo, hi = F(0), F(0)
    for n in (2, 3):
        total = sum(F(4*(-1)**i, n**(2*i+1)*(2*i+1)) for i in range(128))
        lo += total
        hi += total+F(4, n**257*257)
    scale = 1 << 150
    pi = F(lo*scale//1, scale), F(-(-hi*scale//1), scale)
    assert F(157, 50) < pi[0] < pi[1] < F(22, 7)
    return pi


def sine_bounds(j):
    # The first quarter of the circle is enough for the full table.
    lo, hi = pi_interval()
    values = [(0, 0)]

    def bound(x, terms):
        term = x
        result = x
        for k in range(1, terms):
            term *= -x*x/((2*k)*(2*k+1))
            result += term
        return result

    for i in range(1, j//4):
        x, y = 2*i*lo/j, 2*i*hi/j
        assert 0 < x < y < lo/2
        values.append((bound(x, 24)*SCALE//1, -(-bound(y, 25)*SCALE//1)))
    values.append((SCALE, SCALE))
    half = values+values[-2:0:-1]
    table = half+[(-b, -a) for a, b in half]
    assert len(table) == j
    return table


def square_bounds(lo, hi):
    assert lo <= hi
    return 0 if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi)


def triangle(j):
    table = sine_bounds(j)
    phase = [min(k, j-k)-j//4 for k in range(j)]
    out = []
    for l in range(j):
        c, d, s, t = 0, 0, 0, 0
        for k, p in enumerate(phase):
            index = (p-l*k) % j
            a, b = table[index]
            s += a
            t += b
            a, b = table[(index+j//4) % j]
            c += a
            d += b
        x, y = square_bounds(c, d)
        u, v = square_bounds(s, t)
        den = SCALE*j*j
        out.append(((x+u)//den, -(-(y+v)//den)))
    return out


def interval(x):
    return x*SCALE//1, -(-x*SCALE//1)


def smooth(j):
    a = F(1, 3)
    rhs = [1]+[0]*(j-2)+[-a]
    slope, offset = F(1), F(0)
    for r in rhs:
        slope, offset = a*slope, a*offset+r
    y = offset/(1-slope)
    spectrum = []
    for r in rhs:
        y = a*y+r
        spectrum.append(y)
    assert sum(z*z for z in spectrum) == 1
    assert all(spectrum[k]-a*spectrum[k-1] == r for k, r in enumerate(rhs))
    return [interval(z*z) for z in spectrum]


def joint(x, m, initial, eps):
    z = x+(x+1)*eps
    t, total = polynomial(z, m, True)
    return (t+eps*total)/initial-1


def design(case, row, control, h, scale, test):
    size, mode = case
    _, _, n, j, _, m, pos, bits, old, first, second, cost, extra, bank, total = row
    test(case, "indices", row[:5] == (*case, size**2, len(h), scale))
    test(case, "418", m == control[mode+1] and old == control[mode+3])
    x = 1+F(48, scale-24)
    a = polynomial(x, m)
    test(case, "degree", polynomial(x, m-1) < 2 <= a < F(5, 2))
    test(case, "positions", 2**(pos-1) < 16384*(n+1) <= 2**pos)
    for k, target in ((old, 128), (bits, 2048)):
        low = joint(x, m, a, F(1, 2**k))
        high = joint(x, m, a, F(2, 2**k))
        test(case, "joint "+str(target), target*low <= 1 < target*high)
    test(case, "current error", first <= 10**9*low < first+1)
    test(case, "double error", second <= 10**9*high < second+1)
    test(case, "safe bound", 2048*joint(x, m, a, F(1, 1024*19*m*(m+1))) <= 1)
    test(case, "costs", bank == j*n and extra == 4*bank == j**2 and
         cost == m*extra and total == cost+extra+2*j)
    test(case, "extra bits", bits == old+4, True)
    test(case, "extra work", 5*extra < cost, True)
    if size == 10 and mode == 1:
        test(case, "raw comparison", total > 80*bank, True)
    gains = []
    for k, b in enumerate(h):
        gain = polynomial(F(scale+24-2*b, scale-24), m)/a
        assert abs(gain) <= 1 and (b < 24 or abs(gain) <= F(1, 2))
        if k == 1 or k == 4:
            assert gain*a == 1
        if 1 <= k <= n:
            if k in PRIMES:
                ok = b == 0 and gain == 1
            else:
                ok = b >= 24 and 4*gain**2 <= 1 and 16*gain**4 <= 1
            test((*case, k), "steady", ok)
        gains.append(interval(gain**2))
    return gains


def measured(case, row, gains, base, test):
    j = len(gains)
    lower, upper = zip(*base)
    test(case, "input norm", sum(lower) <= SCALE <= sum(upper))
    test(case, "center", 10**6*lower[0] > 635**2*SCALE)
    test(case, "sides", 10**6*max(upper[1:]) < 501**2*SCALE)
    w, q = {}, {}
    tolerance = F(1, 1024)
    error = (1+3*tolerance+tolerance**2)**2-1+tolerance
    assert error*125 < 1

    def check_floor(lo, hi, denominator):
        v = lo*10**9//denominator
        assert v*denominator <= lo*10**9 <= hi*10**9 < (v+1)*denominator
        return v

    for n in range(1, j//4+1):
        wl, wh, ql, qh = 0, 0, 0, 0
        shifted = gains[n:]+gains[:n]
        for (x, y), (a, b) in zip(shifted, base):
            lo = x*a
            hi = y*b
            wl += lo
            wh += hi
            ql += lo*lo
            qh += hi*hi
        w[n] = check_floor(wl, wh, SCALE**2)
        q[n] = check_floor(ql, qh, SCALE**4)
        if n in PRIMES:
            ok = 80*ql > 13*SCALE**4 and ql > (F(77, 500)+error)*SCALE**4
        else:
            ok = 500*qh < 73*SCALE**4 and qh < (F(77, 500)-error)*SCALE**4
        test((*case, n), "power", ok)
        if case[2] and j >= 4*23:
            if n == 4:
                test(case, "four", 1000*wl > 564*SCALE**2)
            if n == 23:
                test(case, "twenty-three", 1000*wh < 559*SCALE**2)

    def ends(values):
        p = min(values[k] for k in values if k in PRIMES)
        c = max(values[k] for k in values if k not in PRIMES)
        return p, c

    pairs = 0
    for p in PRIMES.intersection(w):
        pairs += sum(v > w[p] for k, v in w.items() if k not in PRIMES)
    wp, wc = ends(w)
    qp, qc = ends(q)
    expected = (*case, wp, wc, qp, qc, pairs, w[4], w.get(23, -1),
                q.get(19, -1), q.get(49, -1))
    test(case, "lamp row", row == expected)
    if case[2]:
        test(case, "collision", pairs > 0, True)
        test(case, "minimum prime Q", qp < 180_000_000, True)
        test(case, "maximum nonprime Q", 130_000_000 < qc < 140_000_000, True)
    else:
        test(case, "no reversal", pairs == 0, True)
        test(case, "minimum prime W", wp > 750_000_000, True)
        test(case, "maximum nonprime W", wc < 450_000_000, True)
        test(case, "minimum prime Q", qp > 600_000_000, True)
        test(case, "maximum nonprime Q", qc < 90_000_000, True)


def replay(test, details):
    lamps = read("lamps.csv", "M mode shape Wprime9 Wnonprime9 Qprime9 Qnonprime9 "
                 "reversed W4 W23 Q19 Q49", 16)
    margins = read("margins.csv", "M mode N J H degree position_bits joint_bits old_bits "
                   "at9 double9 filter extra bank total", 8)
    # Endpoint powers in millionths, their squares in trillionths.
    cap = 501**2
    for i, side in enumerate((0, cap, 2*cap, 10**6-635**2)):
        full = min(i, 2)
        value = (10**6-side)**2+16*(full*cap**2+(side-full*cap)**2)
        test(i, "endpoint", value < 16*146*10**9)
    test(0, "minimum", 635**4 > 1625*10**8)
    for control in CONTROL:
        size = control[0]
        h, scales = prepare(size)
        waves = smooth(len(h)), triangle(len(h))
        for mode, scale in enumerate(scales):
            case = size, mode
            costs = next(margins)
            gains = design(case, costs, control, h, scale, test)
            if mode == 0:
                first = costs[7]
            else:
                test(case, "fewer bits", costs[7] < first, True)
            if details:
                print(*costs)
            for shape, signal in enumerate(waves):
                row = next(lamps)
                measured((*case, shape), row, gains, signal, test)
                if details:
                    print(*row)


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
    print("421 checked 16 lamp rows, eight budgets and 916 distorted inputs.")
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
