"""Independent closed shot counts, arc intersections and fork offsets."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent
HALF = F(1, 2)
LIMIT = F(1, 8)


def read(file, fields):
    with (BASE/file).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == fields.split()
        return list(rows)


def constants():
    def atan(k):
        a = F(0)
        for i in range(10, -1, -1):
            a = F(1, 2*i+1)-a/(k*k)
        return a/k
    pi = 4*(atan(2)+atan(3))
    assert pi*pi < 10 and 3*(8+8*pi)+4 < 108
    assert 1+1+HALF+F(1, 6) > F(5, 2)
    assert 1+F(3, 4)+F(9, 32) > 2
    tangent_at_1 = F(4, 3)-F(4, 9)
    tangent_at_2 = F(4, 3)-F(8, 9)
    assert (tangent_at_1+tangent_at_2)/2 == F(2, 3)
    assert 640 < (320-64)*(2+HALF+F(1, 6))


def verify_budgets(misses, details):
    expected = {2: 15, 4: 13, 8: 12, 16: 11, 32: 11, 64: 10}
    keys = {(m, j) for m in expected for j in range(1, 16)}
    wins = {m: set() for m in expected}
    rows = read("budgets.csv", "E m M hit entropy cap hidden saving")
    for e, level, marks, hit, divergence, cap, hidden, flag in rows:
        E, m, M = int(e), int(level), int(marks)
        j = E.bit_length()-1
        keys.remove((m, j))
        assert E == 1 << j and M == E*8
        J = j+3
        # Finite sums from h=0 through J-1.
        weight = 2*M-2
        first_moment = 2*M-2*(J+1)
        K = 36*((7+m)*weight+2*first_moment)
        assert int(cap) == K < 72*M*(m+9) < 1152*E*(m+9)
        failure = F(320*E*weight, M*M*2**(7+m))
        assert 0 < failure < F(5, 8*2**m)
        base = F(E*(2**m-2), 2**(m+1))
        other = base*F(m-1, 36)
        assert F(hit) == base <= K and F(divergence) == other <= K
        if (other > base) != (m == 64):
            misses.append(("expected", E, m))
        num = (E-1)*(E+1)*(2*(m-2)*2**m+3)
        den = 3*2**m
        H = int(hidden)
        assert (H-1)*den < num <= H*den
        assert int(flag) == int(K*den < num)
        if K < H:
            wins[m].add(j)
    assert not keys
    for m, levels in wins.items():
        first = min(levels, default=0)
        if first != expected[m]:
            misses.append(("first crossing", m, first))
        if first:
            for j in range(first, 16):
                if j not in levels:
                    misses.append(("lost advantage", m, 1 << j))
        if details:
            print("m =", m, "first demonstrated saving at E =", 1 << first if first else None)


def principal(x):
    return (x+HALF) % 1-HALF


def intersection(x, y):
    # Intersect the intervals in the unwrapped first coordinate.
    hits = []
    for shift in (-1, 0, 1):
        left, right = max(x, y+shift)-LIMIT, min(x, y+shift)+LIMIT
        if left <= right:
            hits.append((left, right))
    assert len(hits) == 1
    a, b = hits[0]
    return principal((a+b)/2), a == b


def phase(size, start, total):
    return [F(0)]+[start+(total-start)*F(i-1, size-1) for i in range(1, size+1)]


def offsets(values, report):
    M = len(values)-1

    def visit(i, j):
        a = values[j]-values[i]
        b = report(i, j)
        assert -HALF <= b < HALF
        q = round(a-b)
        assert abs(a-b-q) <= LIMIT
        if j == i+1:
            return b, q, q, 0
        mid = (i+j)//2
        x, qx, lx, tx = visit(i, mid)
        y, qy, ly, ty = visit(mid, j)
        correction = q-qx-qy
        assert abs(x+y-b-correction) <= 3*LIMIT
        return b, q, lx+ly, correction+tx+ty

    angle, root, leaves, score = visit(0, M)
    assert angle == 0 and root == values[-1] and score == root-leaves
    return score


def controls(M):
    for initial, total in ((F(1, M), 1), (-F(1, M), -1), (F(6*M-1, 16*M), 0)):
        x = phase(M, initial, total)
        # Every leaf stays strictly within the principal range even
        # at the two extremes of the permitted error interval.
        assert max(abs(u-v) for u, v in zip(x, x[1:]))+LIMIT < HALF
        length = M
        while length >= 2:
            for left in range(0, M, length):
                right = left+length
                mid = (left+right)//2
                parent = x[right]-x[left]
                difference = (x[right]-x[mid])+(x[mid]-x[left])-parent
                allowance = (2 if length == M else 3)*LIMIT
                assert abs(difference)+allowance < HALF
            length //= 2
        assert offsets(x, lambda i, j: principal(x[j]-x[i])) == total
    if M >= 8:
        signals = [F(0)]*(M+1)
        assert round(M*LIMIT) > 0
        assert offsets(signals, lambda i, j: LIMIT if j-i == 1 else F(0)) == 0


def verify_forks(misses):
    remaining = {4, 8, 16, 32, 64, 128, 256}
    for row in read("forks.csv", "M c d E0 Estar boundary zero negative pairs"):
        size, first, second, basic, limit, boundary, zero, negative, pairs = row
        M = int(size)
        remaining.remove(M)
        c = F(9*M-8, 24*M-32)
        d = F(3, 4)-c
        assert F(first) == c and F(second) == d
        assert F(1, M) < d < 3*LIMIT < c < HALF
        assert 0 < F(basic) < F(limit) < M
        assert F(basic) == F(9*M*M, 64*(M-1))
        assert F(limit) == M*M*c*c/(M-1)
        start = phase(M, 3*LIMIT, 0)
        a = phase(M, c, 0)
        b = phase(M, -d, -1)
        for x, target in ((start, basic), (a, limit), (b, limit)):
            cost = M*(x[1]**2+(x[-1]-x[1])**2/(M-1))
            assert cost == F(target)

        def critical(i, j):
            return -HALF if not i and j == 1 else principal(start[j]-start[i])

        assert offsets(start, critical) == int(boundary) == -1
        count = 0
        for i in range(M):
            for j in range(M):
                if i != j:
                    _, touches = intersection(a[j]-a[i], b[j]-b[i])
                    count += int(touches)
        assert count == int(pairs)
        if count != 2:
            misses.append(("boundary pairs", M, count))

        def common(i, j):
            return intersection(a[j]-a[i], b[j]-b[i])[0]

        assert offsets(a, common) == int(zero) == -1
        assert offsets(b, common) == int(negative) == -1
        controls(M)
    assert not remaining


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    errors = []
    constants()
    verify_budgets(errors, args.details)
    verify_forks(errors)
    print("340 verified 90 budgets and seven grid thresholds. Misses", errors)
