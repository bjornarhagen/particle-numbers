"""548. Exact integer checks for two paths of synthetic pilot histories."""

import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = (0, 1, 2, 5, 10)


def possibilities():
    pairs = []
    for high in product((0, 1), repeat=4):
        if not (high[0] or high[1]) or not (high[2] or high[3]):
            continue
        for low in product((0, 1), repeat=4):
            if not (low[0] or low[2]) or not (low[1] or low[3]):
                continue
            if not any(a and b for a, b in zip(high, low)):
                pairs.append((high, low))
    assert len(pairs) == 2
    for high, low in pairs:
        assert high[1] == high[2] == 1-high[0] and high[0] == high[3]
        assert all(a+b == 1 for a, b in zip(high, low))
    # Set e=3d. Along every orbit of pitch d take parity as the high value.
    for i in (0, 1):
        high = tuple((i+a) % 2 for a in (0, 1, 3, 4))
        assert (high, tuple(1-t for t in high)) in pairs
    return pairs


def site_counts(N, axis, steps, full):
    M = N-180
    den = 70*N*M
    start = N*M
    d, e = den//M, 3*den//N
    shift = (d, e)[axis]
    assert shift*steps*180 == den
    indices = range(steps) if full else (0, 1, steps//2, steps-2, steps-1)
    points = max_n = phase = 0
    min_n = N*2
    for j in indices:
        base = start-j*shift
        for w in (base, base-d, base-e, base-d-e):
            assert w*68 <= den <= w*120
            r = (2*N*w+3*den)//(6*den)
            q = (r*den+w)//(2*w)
            n = 6*q
            error = abs(n*w-3*r*den)
            assert abs(N-n) <= 180 and error*68 <= 3*den
            min_n = min(min_n, n)
            max_n = max(max_n, n)
            phase = max(phase, error)
            points += 1
    return points, min_n, max_n, (10**9*phase+den-1)//den


def tests():
    transitions = possibilities()
    for g in CASES:
        N = 99495000*9**g
        L = isqrt(N)//300
        M = N-180
        assert 6308**2*5*9**g < 2*M < 6309**2*5*9**g
        assert 3642**2*15*9**g < 2*N < 3643**2*15*9**g
        assert M % 180 == N % 540 == 0
        ends = []
        for axis, steps in enumerate((M//180, N//540)):
            move = {high[0]: high[axis+1] for high, _ in transitions}
            assert move == {0: 1, 1: 0}
            counts = site_counts(N, axis, steps, g == 0)
            end = [move[i] if steps % 2 else i for i in range(2)]
            ends.append(end)
            yield (g, N, L, axis, steps, *counts, 0, end[0])
        assert all(a != b for a, b in zip(*ends))


def controls():
    for g in CASES:
        N = 99495000*9**g
        M, L = N-180, isqrt(N)//300
        r = (N+105)//210
        n = 210*r
        assert 75 <= n-M <= 285
        a = isqrt(n)
        for l in (L, 10*L):
            scale = Q((n-M)*l, M)
            low = Q(".07")*Q("3.14")*Q("2.5")*scale*a
            high = Q(".075")*Q("3.15")*Q("2.5")*scale*(a+1)+Q(25, 2*a)
            yield (g, N, n, L, l, low*10**6//1, -(-high*10**6//1))


def write(name, header, data):
    with (HERE/name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    rows = list(tests())
    extra = list(controls())
    fields = "g N L axis steps points min_n max_n max_phase start end"
    write("tests.csv", fields, rows)
    write("controls.csv", "g N n L l lower upper", extra)
    print("g=0", rows[:2])
    print("visits", sum(r[5] for r in rows))
    print("largest short upper", max(r[-1] for r in extra[::2]))
    print("smallest long lower", min(r[-2] for r in extra[1::2]))
