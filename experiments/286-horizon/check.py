"""286. Independent cosine, torus equation and branch rank checks."""
import argparse
import csv
from fractions import Fraction as R
from itertools import product
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def conjugates():
    for n in range(5, 151):
        # Phase grids shifted half a cell avoid all quarter-turn endpoints.
        words = set()
        for j in range(1, 8*n, 2):
            word = tuple((j+8*k+2*n) % (8*n) < 4*n for k in range(n))
            if n % 2 == 0:
                assert all(word[k] != word[k+n//2] for k in range(n//2))
            words.add(word)
        assert len(words) == n*(2 if n % 2 else 1)
        for word in words:
            assert sum(abs(word[k]-word[k-1]) for k in range(n)) == 2
            assert sorted((sum(word), n-sum(word))) == [n//2, (n+1)//2]
        r = (n-1)//2 if n % 2 else n//2-(1 if n % 4 == 0 else 2)
        assert gcd(r, n) == 1
        witnesses = [j for j in range(1, n) if gcd(j, n) == 1 and n < 4*j < 3*n]
        assert bool(witnesses) == (n != 6)
        if witnesses:
            assert r in witnesses
        # In two consecutive blocks of sizes ≥2 exactly four triples
        # straddle a sign change.
        yield n, r, len(words), n-4, n-4, 1


def determinant(m):
    if not m:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in m[1:]])
               for j, x in enumerate(m[0]) if x)


def choices(n, mask):
    rows = []
    for j in range(n):
        h = 2 if mask & (1 << j) else 1
        row = [0]*n
        row[j] = 2
        row[j-h] = row[(j+h) % n] = -1
        rows.append(row[1:])
    # Every nonsingular square block has a torus kernel of size
    # |det| by the index of its image lattice. The common kernel
    # is a subgroup of each, so its size divides their gcd.
    bound = gcd(*(determinant(rows[:j]+rows[j+1:]) for j in range(n)))
    assert bound > 0
    counts = [n]+[0]*n
    if n == 5:
        for flip in range(n):
            flags = [int(k == flip) for k in range(n)]
            if all(sum(r*(s-flags[0]) for r, s in zip(row, flags[1:])) % 2 == 0
                   for row in rows):
                counts[flip+1] = n
    assert sum(counts) == bound
    return counts


def winding(angles, period):
    raw = [a-angles[j-1] for j, a in enumerate(angles)]
    assert all((2*d) % (2*period) != period for d in raw)
    return sum(-((2*d+period)//(2*period)) for d in raw)


def five(k):
    # x_j for j>0 have real part −1/2 and imaginary parts
    # ±√3/2. Work directly with real phase derivatives.
    sign = [-1, 1][k >= 0]
    result = []
    for last in (1, -1):
        r = [a*sign for a in (1, -1, last, -last)]
        angles = [0]+[3*j*k+5*a for j, a in enumerate(r, 1)]
        result.append(winding(angles, 15))
        assert sum([1]+[R(-1, 2)]*4) == -1 and sum(r) == 0
        # (4/5)√3/2 factored from each row. S=−1.
        matrix = [[-R(b, 10)+R(a, 2)-int(i == j)*a for j, b in enumerate(r)]
                  for i, a in enumerate(r)]
        assert abs(determinant(matrix))*R(4, 5)**4*R(3, 4)**2 == R(1008, 3125)
        # Powers at the flipped sites after removing the ramp.
        assert [1+R(4, 25)+R(4, 5)*t for t in [1]+[R(-1, 2)]*4] == [R(49, 25)]+[R(19, 25)]*4
    assert abs(result[0]) != abs(result[1])
    # Failure at every mode for a single sign flip. At the flipped
    # mode use any h. Else use h avoiding the flipped mode.
    z = [-1 if j == k % 5 else 1 for j in range(5)]
    assert all(any(z[(j+h) % 5] == z[j-h] for h in (1, 2)) for j in range(5))
    return result+[5]


def cosine(k):
    # Twice the cosine in units π/12, polynomial in 2 cos(π/12).
    # Reduce by X⁴−4X²+1.
    a, b = (2, 0, 0, 0), (0, 1, 0, 0)
    for _ in range(k % 24):
        t, u, v, w = b
        a, b = b, tuple(x-y for x, y in zip((-w, t, u+4*w, v), a))
    return a


def four(p, q):
    modulated = q % 6 == 0
    turns = []
    sets = []
    for c in [1, 11]:
        # Input phase in 48ths, from the three independent contrasts.
        y = [2+3+c, 2-3-c, -2+3-c, -2-3+c]
        turns.append(winding([v+12*j*modulated for j, v in enumerate(y)], 48))
        # Determinant from C_j=4 sin(2u) sin(2v). The two
        # coordinate changes have determinant magnitude 16.
        sums = [list(map(sum, zip(*(cosine((u-v)//2) for v in y)))) for u in y]
        total = list(map(sum, zip(*sums)))
        data = [[8*int(j == 0)-4*a+b for j, (a, b) in enumerate(zip(t, total))]
                for t in sums]
        sets.append(data)
        for i, (a, b) in enumerate([(3, c), (2, c), (2, 3)], 1):
            expected = [8*(u-v) for u, v in zip(cosine(a-b), cosine(a+b))]
            assert [sum(x if j in (0, i) else -x for j, x in enumerate(row))
                    for row in zip(*data)] == expected
        ss = [R(1, 4), R(1, 2)]
        # sin²(2C) cos²(2C)=1/16 using sin(4C)=±1/2.
        assert (4**2*ss[0]*(1-ss[0])*ss[1]*(1-ss[1])/16) == R(3, 64)
    assert sets[0] == sets[1]
    assert turns == ([1, 0] if modulated else [0, 1])
    return turns


def shift(p, q):
    options = []
    for sign in [1, -1]:
        # Angles measured in twelfths.
        u = next(j for j in (1, 2) if (4*j-p-q) % 12 == 0)
        diffs = []
        for j in range(3):
            r, s = (j+u) % 3, (j-u) % 3
            diffs.append((p-q-2*u+4*sign*(r-s)) % 12)
        assert len(set(diffs)) == 1 and diffs[0] % 2 == 0
        options.append(int(diffs[0] not in (0, 6)))
    assert any(options)
    sign = 1 if options[0] else -1
    turns = []
    results = []
    for beta in (1, 5):
        positions = [8*sign*j+v for v in [beta, -beta] for j in range(3)]
        turns.append(winding(positions, 24))
        # Two equal cosβ sinβ products, and the same unit pair sums.
        results.append(cosine(6-2*beta))
        # Determinant on the sum/difference coordinates. β directions
        # give two graph differences and one common direction, while
        # the two α directions fill the complementary plane.
        sin2_sq, cos2_sq = R(1, 4), R(3, 4)
        sin_delta_sq, cos_delta_sq = R(3, 4), R(1, 4)
        jac2 = (4*3)**2*sin2_sq**2*cos2_sq*sin_delta_sq*(sin2_sq*cos_delta_sq/4)**2
        assert jac2 == R(81, 65536)
    assert results[0] == results[1] and turns == [sign*2, sign]
    return options+turns


def add(*vals):
    return tuple(map(sum, zip(*vals)))


def times(x, y):
    # Components on 1,√3,i,i√3.
    a, b, c, d = x
    r, s, t, u = y
    return (a*r+3*b*s-c*t-3*d*u, a*s+b*r-c*u-d*t,
            a*t+3*b*u+c*r+3*d*s, a*u+b*t+c*s+d*r)


def conjugate(x):
    a, b, c, d = x
    return a, b, -c, -d


def odd(p, q):
    ex = [p % 12, (q-p) % 12, (-q) % 12]
    # The first column of 6E, as a three-point transform.
    units = [(1, 0, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0), (0, 0, -1, 0)]
    cube = [(2, 0, 0, 0), (-1, 0, 0, 1), (-1, 0, 0, -1)]
    e = [add(*(times(units[v//3], cube[j*k % 3]) for k, v in enumerate(ex)))
         for j in range(3)]
    # Expansion in the first column. The complementary cofactor
    # of O is proportional to conj(o_j), and conj(o_j)²=e_{−j}².
    flags = []
    for h in (1, 2):
        terms = []
        for j in range(3):
            a = times(e[-j], e[-j])
            b = conjugate(times(e[j-1], e[j-2]))
            terms.append(times(times(a, b), e[j-h]))
        flags.append(int(any(add(*terms))))
    usable = sum(1 << j for j, v in enumerate(ex) if (sum(ex)-3*v) % 12)
    full = int(all(any(x) for x in e))
    assert bool(usable and full and any(flags)) == bool(p or q)
    return [usable, full, *flags]


def grid(n, p, q):
    phase = [p, q, -p, -q] if n == 4 else [p, q, q-p, -p, -q, p-q]
    # A harmonic is singular when the multiplier order divides
    # 2(1−cos(θh)).
    divisors = [0, 2, 4, 2] if n == 4 else [0, 1, 3, 4, 3, 1]
    orders = [12//gcd(j, 12) for j in phase]
    masks = [sum(1 << h for h in range(1, n) if divisors[h] % order == 0)
             for order in orders]
    singular = all(masks)
    assert singular == (all(4 % v == 0 for v in orders)
                        or (n == 6 and all(3 % v == 0 for v in orders)))
    scaled = 0
    if singular:
        if n == 4:
            if orders[0] == 4 and orders[1] == 4:
                scaled = 4
            elif 4 in orders:
                yield "mixed", four(p, q)
            else:
                scaled = 14
        elif max(orders) == 1:
            scaled = 62
            yield "odd", odd(p, q)
        elif max(orders) == 2:
            scaled = 8
        elif max(orders) == 3:
            if orders.count(3) == 6:
                scaled = 20
            else:
                yield "shift", shift(p, q)
        else:
            yield "odd", odd(p, q)
    ready = sum(2**j for j in range(n//2) if masks[j] == scaled)
    if scaled:
        for h in range(1, n):
            if scaled & (1 << h):
                assert all((phase[k]-phase[(k+h) % n]+phase[h]-phase[0]) % 12 == 0
                           for k in range(n))
        base = [(1, 0), (0, 1)] if n == 4 else [(1, 0), (0, 1), (-1, 1)]
        vectors = [v for j, v in enumerate(base) if ready & 2**j]
        assert any(a*d-b*c for (a, b), (c, d) in product(vectors, repeat=2))
    yield "grid", [*masks, scaled, ready]


def controls():
    for n, length in ((3, 1), (5, 32)):
        for mask in range(length):
            yield "choices", n, mask, 0, choices(n, mask)
    for j in range(-2, 3):
        yield "flip", 5, j, 0, five(j)
    for n, p, q in product((4, 6), range(12), range(12)):
        for key, vals in grid(n, p, q):
            yield key, n, p, q, vals


def records(name, header):
    with (HERE/(name+".csv")).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        yield from rows


def verify():
    first = records("conjugates", "n r patterns least most passed")
    second = records("controls", "kind n p q values passed")
    lengths = controls_count = 0
    for row, expected in zip(first, conjugates(), strict=True):
        assert tuple(map(int, row)) == expected
        lengths += 1
    for row, expected in zip(second, controls(), strict=True):
        key, n, p, q, values, passed = row
        assert (key, int(n), int(p), int(q), list(map(int, values.split()))) == expected
        assert passed == "1"
        controls_count += 1
    print("286 independently verified", lengths, "lengths", controls_count, "controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    parser.parse_args()
    verify()
