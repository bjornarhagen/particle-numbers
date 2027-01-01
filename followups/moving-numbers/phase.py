"""Two shifted copies and one alternating color sensor. Run with python3 -B."""
from itertools import product
from math import gcd
import numpy as np


def step(p, n):
    x, y = p
    return (1 - y) % n, x % n


def advance(p, t, n):
    for _ in range(t % 4):
        p = step(p, n)
    return p


def color(p, n):
    x, y = p
    return (x*x + y*y) % n


def shifted(p, n, v=(3, 2)):
    return ((p[0] + v[0]) % n, (p[1] + v[1]) % n)


def views(p, n):
    return (p[0] + p[1]) % n, (p[0] - p[1]) % n


def four(p, t, n, v=(3, 2), lifted=False):
    """Simulate the alternating detector. Second copy prepared one tick behind."""
    a, b = p, advance(shifted(p, n, v), -1, n)
    a, b = advance(a, t, n), advance(b, t, n)
    result = []
    for j in range(4):
        sample = a if j % 2 == 0 else b
        result.append(color(sample, 2*n if lifted and j % 2 == 0 else n))
        a, b = step(a, n), step(b, n)
    if lifted:
        bit = (result[0]//n + result[2]//n) % 2
        result[0] %= n
        result[2] %= n
        return tuple(result), bit
    return tuple(result)


def decode(record, n, bit=None):
    """Inputs are the four colors, width and optional high-bit parity only."""
    p, q, r, s = record
    divisor = gcd(2, n)
    h = n//divisor
    signature = (q - s - p + r) % n
    labels = (5, 1, -5, -1)
    key = {2*a % n: k for k, a in enumerate(labels)}
    if len(key) != 4 or gcd(5, n) != 1:
        raise ValueError("Width outside the tested formula")
    # In batch mode one observation window covers a whole block.
    lo, hi = int(np.min(signature)), int(np.max(signature))
    assert lo == hi
    t = key[lo]
    a, b = labels[t], labels[(t + 1) % 4]
    doubled = (p + 2 - r) % n
    if bit is not None:
        assert n % 2 == 0
        total = ((p + 2 - r + n*bit) % (2*n)) // 2
        modulus = n
    elif divisor == 1:
        total, modulus = (doubled * ((n+1)//2)) % n, n
    else:
        total, modulus = doubled//2, h
        if h % 2:
            total = total + ((p - total) % 2)*h
            modulus = n
    diff = ((q - p - 13 - a*total) * pow(b, -1, modulus)) % modulus
    for _ in range(t):
        total, diff = (1 - diff) % modulus, (total - 1) % modulus
    return t, total, diff


def test_small(n):
    records = {}
    for p in product(range(n), repeat=2):
        for t in range(4):
            row = four(p, t, n)
            assert row == tuple(color(advance(z, k, n), n)
                                for k in (t, t+2) for z in (p, shifted(p, n)))
            w = n if n % 4 else n//2
            assert decode(row, n) == (t, *views(p, w))
            records.setdefault(row, set()).add(views(p, n))
            if n % 2 == 0:
                reduced, bit = four(p, t, n, lifted=True)
                assert row == reduced
                assert decode(row, n, bit) == (t, *views(p, n))
    assert {len(v) for v in records.values()} == ({2} if n % 4 == 0 else {1})
    return n*n*4


def short_record(p, t, n, schedule):
    pair = (p, shifted(p, n))
    return tuple(color(advance(pair[who], t+k, n), n) for who, k in schedule)


def counterexample(n, schedule):
    """Produce two conflicting launch sums for any fixed three-read schedule."""
    twice = int(sum(who for who, _ in schedule) >= 2)
    k = next((k for who, k in schedule if who != twice), 0)
    center = advance((0, 0), -k, n)
    for dx, dy in [(0, 0), (-2, 3)]:
        x, y = shifted(center, n, (dx, dy))
        offset = (-3*twice, -2*twice)
        lhs = shifted((x, y), n, offset)
        rhs = shifted((1-x, 1-y), n, offset)
        assert short_record(lhs, 0, n, schedule) == short_record(rhs, 2, n, schedule)
        if views(lhs, n)[0] != views(rhs, n)[0]:
            return
    raise AssertionError("No witness")


def controls(n):
    for schedule in product(product(range(2), range(4)), repeat=3):
        counterexample(n, schedule)
    # If the alternator's first channel is unknown, a cyclic shift can lie.
    a, b = four((-2, -2), 0, n), four((0, 1), 0, n)
    assert a[1:] + a[:1] == b and a == tuple(j % n for j in (8, 1, 18, 1))
    # No unknown-phase single copy can separate these two launch sums.
    assert all(color(advance((0, 0), 1+k, n), n)
               == color(advance((1, 0), k, n), n) for k in range(4))
    if n == 2028:
        p = advance((338, -338), -1, n)
        r = advance((-338, 338), -1, n)
        assert four(p, 1, n, (2, 1)) == four(r, 1, n, (2, 1))
        assert views(p, n//2)[0] != views(r, n//2)[0]
        assert four(p, 1, n) != four(r, 1, n)


def smaller_offsets():
    """Every offset in the smaller box loses at least one view at width 2028."""
    n = 2028
    for v in product(range(-2, 3), repeat=2):
        conflicts = {}
        failed = False
        for t, j in product(range(4), (0, 1, -1, 338, -338)):
            p = advance((j, -j), -t, n)
            code = four(p, t, n, v)
            reading = views(p, n//2)
            failed |= conflicts.setdefault(code, reading) != reading
        assert failed
    print("All 25 smaller offsets have conflicts at width 2028")


def sweep(n):
    """Check all points in modest blocks. The phase is withheld from decode."""
    w = n if n % 4 else n//2
    x = np.arange(n, dtype=np.int64)[None, :]
    for low in range(0, n, 48):
        y = np.arange(low, min(n, low + 48), dtype=np.int64)[:, None]
        p = (x, y)
        for t in range(4):
            if w == n:
                row = four(p, t, n)
            else:
                row, bit = four(p, t, n, lifted=True)
                phase, total, diff = decode(row, n, bit)
                assert phase == t
                assert np.array_equal(total, (x+y) % n)
                assert np.array_equal(diff, (x-y) % n)
            phase, total, diff = decode(row, n)
            assert phase == t
            assert np.array_equal(total, (x+y) % w)
            assert np.array_equal(diff, (x-y) % w)
    print(n, "windows", 4*n*n, "base modulus", w,
          "extra bit" if w != n else "no extra bit", "passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    small = [n for n in range(3, 39) if gcd(n, 5) == 1 and len({a%n for a in (10, 2, -10, -2)}) == 4]
    print("Small grids", *small)
    print("Small windows", sum(test_small(n) for n in small))
    for n in small + list(range(2026, 2030)):
        controls(n)
    print("All", (len(small)+4)*512, "three-read schedules have conflicting sums")
    print("Unknown first channel, single-copy and offset controls passed")
    smaller_offsets()
    for n in range(2026, 2030):
        sweep(n)
