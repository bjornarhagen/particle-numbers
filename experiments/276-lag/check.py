"""Independent phase, full autocorrelation and fixed-point checks."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as R
from itertools import product
from math import comb, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT, OUT, ROOT_SCALE, FIRST = 1024, 1 << 48, 1 << 80, 425
E = R(1, 1 << 40)
P = -3, 4
Q = 0, -5


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def conjugate(a):
    return a[0], -a[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def scale(z, r):
    return z[0]*r, z[1]*r


def norm(z):
    return z[0]**2+z[1]**2


def constants():
    d, disk = R(1, UNIT), R(1, 50)
    for k in ((1+d)**2/128, (1+d)*(5+d)/384):
        assert k < R(1, 75)
    bound = R(1, 75)
    assert 60*(3*d+bound) < 1 and (2*d+2*bound)*100 < 3
    assert 5+d < 128
    for target, beta, cap in [((2, 4), 1, R(3, 2)), ((5, -5), 1, R(3, 2)),
                              ((-3, 29), 5, R(6))]:
        square = R(norm(target), 25)
        assert square <= cap*cap
        change = (2*cap+disk)*disk
        assert abs(square-1-beta**2)+change < 2*beta*R(5, 6)
    assert R(6, 5)+disk < R(5, 3) and 4*(1-R(25, 36)) > 1
    assert R(9, 25) < R(1, 2)
    assert R(3, 5)-4*R(3, 29) > R(18, 100) > R(1, 15)
    assert 10+2*d+(2+E)*bound < 15
    assert R(1, 60)+15*E < disk
    assert 1+30*R(100, 94) < 64


def center(n, bits):
    if n == 3:
        z = P, (0, 5)
        if bits[0]:
            q = (-3, 29)
            reflection = scale(mul(q, q), R(FIRST, 5*norm(q)))
            points = [mul(reflection, conjugate(v)) for v in z]
            assert all(r.denominator == 1 for p in points for r in p)
            u, v = [tuple(map(int, p)) for p in points]
        else:
            u, v = (scale(p, FIRST//5) for p in z)
        return [(FIRST, 0), u, conjugate(v)]
    points = [(FIRST, 0)]
    for j in range(1, n):
        m = min(j, n-j)
        direction = P if m % 2 else Q
        flip = bits[m-1]
        if 2*m != n and bool(flip) == (j == m):
            point = (5, 0)
        else:
            point = conjugate(direction) if flip else direction
        points.append(scale(point, FIRST//5))
    return points


def verify_signs(z, bits):
    n = len(z)
    for j, bit in enumerate(bits, 1):
        area = z[j][1] if j*2 == n else mul(z[j], z[-j])[1]
        assert area and (area > 0) == ((j+bit) % 2 == 1)



def winding(z):
    # Use the negative ray of slope 1/5. Count a downward crossing as +1.
    turns = 0
    for i, curr in enumerate(z):
        prev = z[i-1]
        a = prev[1]*5-prev[0]
        b = curr[1]*5-curr[0]
        assert a and b
        if (a > 0) != (b > 0):
            area = mul(conjugate(prev), curr)[1]
            assert area
            if b*area < 0:
                turns += 1 if b < 0 else -1
    return turns


def prediction(n, bits):
    if n == 3:
        return int(bits[0] == 0)
    return sum((s == t) ^ (j % 2) for j, (s, t)
               in enumerate(zip(bits, bits[1:]))) - (len(bits)-1)//2


def base(n, j):
    q = P if j % 2 else Q
    if n == 3:
        q = add(q, (0, 25))
    elif 2*j == n:
        q = add(q, conjugate(q))
    else:
        q = add(q, (5, 0))
    return scale(q, R(1, 5))


def errors(z, denominator, t):
    # Full double sum, including the site-zero terms and total power.
    n = len(z)
    G = 128*n*denominator*UNIT
    r = [128*n*UNIT]+[UNIT*(5 if n == 3 and k == 2 else 1)+t*(-1)**k
                       for k in range(1, n)]
    y = [scale(p, a) for p, a in zip(z, r)]
    c = [(0, 0)]*n
    for j, w in enumerate(y):
        for k, v in enumerate(y):
            h = (k-j) % n
            c[h] = add(c[h], mul(conjugate(w), v))

    targets = [(R(sum(a*a for a in r), 128*n*UNIT**2), 0)]+[None]*(n-1)
    for h in range(1, n//2+1):
        d = (5, 0) if 2*h == n else (3, 4)
        targets[h] = add(base(n, h), scale(d, R(t, 5*UNIT)))
        targets[-h] = conjugate(targets[h])
    return [add(scale(raw, R(128*n, G**2)), scale(goal, -1))
            for raw, goal in zip(c, targets)]


def radical(u):
    assert u > 0
    return R(isqrt((u*ROOT_SCALE**2)//1), ROOT_SCALE)


def grid(z):
    return tuple((v*OUT + R(1, 2))//1 for v in z)


def replay(n, bits, t, z):
    scale_in = FIRST
    beta = 5 if n == 3 else 1
    for _ in range(12):
        deltas = errors(z, scale_in, t)
        updated = [(OUT, 0)]+[None]*(n-1)
        for j, bit in enumerate(bits, 1):
            side = (-1)**(j+bit+1)
            pre = add(z[j], scale(conjugate(z[-j]), beta))
            s = add(scale(pre, R(1, scale_in)), scale(deltas[j], -1))
            assert norm(add(s, scale(base(n, j), -1))) <= R(1, 2500)
            if 2*j == n:
                assert not s[1]
                updated[j] = grid((s[0]/2, side*radical(4-s[0]**2)/2))
                continue
            square = norm(s)
            b = square + 1 - beta**2
            h = radical(4*square - b**2)
            u = scale(mul(s, (b, side*h)), 1/(2*square))
            v = scale(add(s, scale(u, -1)), R(1, beta))
            updated[j], updated[-j] = grid(u), grid(conjugate(v))
        z, scale_in = updated, OUT
    return z


def controls():
    for n in range(2, 25):
        m = n//2
        counts = defaultdict(int)
        distance = 4*FIRST**2
        for bits in product((0, 1), repeat=m):
            z = center(n, bits)
            assert all(norm(v) == FIRST**2 for v in z)
            verify_signs(z, bits)
            for j in range(1, m+1):
                amount = add(z[j], scale(conjugate(z[-j]), 5 if n == 3 else 1))
                assert amount == scale(base(n, j), FIRST)
            distance = min(distance, min(norm(add(z[j-1], z[j])) for j in range(n)))
            w = winding(z)
            assert w == prediction(n, bits)
            counts[w] += 1
        assert 100*distance > FIRST**2
        forecast = {j-(m-1)//2: 2*comb(m-1, j) for j in range(m)}
        assert counts == ({1: 1, 0: 1} if n == 3 else forecast)
        yield "center", n, (R(distance, FIRST**2), min(counts),
                            *(counts[j] for j in sorted(counts)))
        if n == 3:
            lost = tuple(norm(errors(center(n, (bit,)), FIRST, 0)[1]) for bit in (0, 1))
            assert set(lost) == {R(5, 384)**2} and min(lost) > R(1, 10000)
            yield "ignored", n, lost
        elif n >= 4:
            g = 128*n
            pair = R(2*g*g-9*g+2*n-2, 2*g*g), R(2*g+n-2, g)
            assert pair[0] > 0 and 4*pair[1] < 9
            yield "impossible", n, pair


def rows(name, fields):
    with (ROOT/(name+".csv")).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == fields.split()
        yield from reader


def keys():
    for n in (*range(2, 14), 17):
        for reversed_bits in product((0, 1), repeat=n//2):
            label = sum(d << j for j, d in enumerate(reversed_bits[::-1]))
            for t in range(-1, 2):
                yield n, t, label, reversed_bits[::-1]


def check():
    constants()
    control_count = 0
    for row, (name, n, expected) in zip(rows("controls", "name n values passed"),
                                         controls(), strict=True):
        key, length, values, passed = row
        assert key == name and int(length) == n and passed == "1"
        assert tuple(map(R, values.split())) == expected
        control_count += 1
    count = 0
    peak = R(0)
    cases = rows("cases", "n t label winding near2 error2 directions passed")
    for row, (n, t, label, bits) in zip(cases, keys(), strict=True):
        assert tuple(map(int, row[:3])) == (n, t, label) and row[-1] == "1"
        turns, near2, error2, directions = row[3:-1]
        values = list(map(int, directions.split()))
        z = list(zip(values[::2], values[1::2], strict=True))
        assert len(z) == n and z[0] == (OUT, 0)
        initial = center(n, bits)
        assert replay(n, bits, t, initial) == z
        verify_signs(z, bits)
        assert winding(z) == prediction(n, bits) == int(turns)
        assert all((1-E)**2 < R(norm(p), OUT**2) < (1+E)**2 for p in z)
        near = max(norm(add(scale(a, R(1, FIRST)), scale(v, R(-1, OUT))))
                   for a, v in zip(initial, z))
        assert near == R(near2) < R(1, 400)
        error = max(map(norm, errors(z, OUT, t)))
        assert error == R(error2) < 16*E**2
        peak = max(peak, error)
        count += 1
    print("276 verified", count, "cases", control_count, "controls",
          "largest squared error", float(peak))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    cli.add_argument("--replay", action="store_true")
    cli.parse_args()
    check()
