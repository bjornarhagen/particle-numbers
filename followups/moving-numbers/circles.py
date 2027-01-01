"""Experimental modular circle observer. Python 3.12 and NumPy, assertions on."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt

import numpy as np


def norm(x, y, n):
    return (x*x + y*y) % n


def read(x, y, n):
    return norm(x, y, n), norm(1-y, x, n), norm(1-x, 1-y, n)


def add(a, b, n):
    return tuple((s+t) % n for s, t in zip(a, b))


def multiply(a, b, n, sign):
    x, y = a
    r, s = b
    return (x*r + sign*y*s) % n, (x*s+y*r) % n


def hidden(n):
    if n % 2:
        return {(0, 0)}
    h = n//2
    if h % 2:
        return {(0, 0), (h, h)}
    return set(product((0, h), repeat=2))


def decode_sum(q0, q2, n):
    double = (q0 + 2 - q2) % n
    if n % 2:
        return (double * ((n+1)//2)) % n
    if n % 4 == 0:
        raise ValueError("sum is ambiguous")
    low = double//2
    return low + ((q0-low) % 2)*(n//2)


def small():
    """Check whole fibres and operations, including nonprime sizes."""
    for n in range(2, 33):
        points = list(product(range(n), repeat=2))
        fibres = defaultdict(set)
        sums = defaultdict(set)
        for x, y in points:
            a, b, c = read(x, y, n)
            fibres[a, b, c].add((x, y))
            sums[a, c].add((x+y) % n)
            assert norm(y, 1-x, n) == (a-b+c) % n
        assert all(len(s) == (2 if n % 4 == 0 else 1) for s in sums.values())
        if n % 4:
            assert all({decode_sum(a, c, n)} == s for (a, c), s in sums.items())
        shifts = hidden(n)
        for group in fibres.values():
            representative = min(group)
            assert group == {add(representative, h, n) for h in shifts}
        for h in shifts:
            for z in points:
                for sign in (-1, 1):
                    assert multiply(h, z, n, sign) in shifts
    print("Sizes 2..32: all fibres, opposite sums and ideal tests passed")


def dynamics():
    """Test also maps other than a quarter turn and noninvertible maps."""
    count = recoveries = 0
    for n in range(2, 15):
        for u, v, c, d in [(0, 1, 1, 0), (2, 1, 3, -1), (-1, 2, 0, 3),
                           (1, 0, 3, 2), (0, 0, 1, 1), (1, 1, 0, 0)]:
            m, B = u*u+v*v, c*c+d*d
            det = -4*m*v*B
            for x0, y0 in product(range(n), repeat=2):
                x, y = x0, y0
                q = []
                for _ in range(12):
                    q.append(norm(x, y, n))
                    x, y = (u*x-v*y+c) % n, (v*x+u*y+d) % n
                for a, b, e, f in zip(q, q[1:], q[2:], q[3:]):
                    assert f == ((m+2*u)*e - m*(1+2*u)*b + m*m*a + (1-m)*B) % n
                    count += 1
                if gcd(det, n) == 1:
                    r, s = 2*(c*u+d*v), 2*(d*u-c*v)
                    t, w = r*u+s*v, s*u-r*v
                    assert r*w-s*t == det
                    j = q[1]-m*q[0]-B
                    k = q[2]-m*q[1]-B-2*u*B
                    inv = pow(det, -1, n)
                    assert ((w*j-s*k)*inv % n, (r*k-t*j)*inv % n) == (x0, y0)
                    recoveries += 1
    # Keep the sensor but change the update to a nonlinear one.
    x = y = 0
    q = []
    for _ in range(4):
        q.append(norm(x, y, 2027))
        x, y = (1-y+x*x) % 2027, x
    assert (q[2]-q[1]+q[0]) % 2027 != q[3]
    print("Affine predictions:", count, "state restorations:", recoveries)
    print("Nonlinear control:", q, "quarter-turn prediction:", q[2]-q[1]+q[0])


def prime(p):
    return p > 1 and all(p % k for k in range(2, isqrt(p)+1))


def sweep(n):
    """Exact integer blocks. Derive all four readings by moving the points."""
    histogram = np.zeros(n, dtype=np.int64)
    next_one = np.zeros(n, dtype=bool)
    x = np.arange(n, dtype=np.int64)[None, :]
    for start in range(0, n, 48):
        y = np.arange(start, min(n, start+48), dtype=np.int64)[:, None]
        a, b = x, y
        seq = []
        for _ in range(4):
            seq.append(norm(a, b, n))
            a, b = (1-b) % n, a
        q0, q1, q2, q3 = seq
        histogram += np.bincount(q0.ravel(), minlength=n)
        next_one[q1[q0 == 1]] = True
        assert np.array_equal((q2-q1+q0) % n, q3)
        assert np.all((q1+1-q2-2*x) % n == 0)
        assert np.all((q0+1-q1-2*y) % n == 0)
        if n % 4:
            assert np.array_equal(decode_sum(q0, q2, n), (x+y) % n)
        else:
            for q, twin in zip(seq, read(x+n//2, y, n)):
                assert np.array_equal(q, twin)
            assert np.all((x+y+n//2) % n != (x+y) % n)
    assert histogram.sum() == n*n
    if prime(n):
        eps = 1 if n % 4 == 1 else -1
        assert histogram[0] == n + (n-1)*eps
        assert np.all(histogram[1:] == n-eps)
        assert next_one.sum() == (n-eps+2)//2
    if n == 2026:
        assert prime(1013)
        assert all(k == (4050 if j % 1013 == 0 else 2024)
                   for j, k in enumerate(histogram))
    print(n, "points", n*n, "zero", int(histogram[0]), "successors of 1",
          int(next_one.sum()), "size:colors", dict(sorted(Counter(map(int, histogram)).items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    small()
    dynamics()
    for size in range(2026, 2030):
        sweep(size)
