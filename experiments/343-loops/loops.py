"""Enumerate reflected encounters and price multiple near-tick loops."""
import csv
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID = 2**42
SCALE = 2**168
ORDER = 320
TAIL = -(-(F(9, 2)*F(7, 9)**(ORDER+1)*SCALE)//1)
SPACINGS = (F(1, 16), F(1, 4), F(1), F(25, 16), F(2), F(4), F(8))


def prefixes(m, counts=()):
    # The far points to each center's left form a prefix.
    if len(counts) == m:
        yield counts
        return
    for length in range(counts[-1] if counts else 0, len(counts)+1):
        yield from prefixes(m, counts+(length,))


def gaps_for(m, r):
    # Weights and positions in quarters. Finite distances are at
    # most 8(m−1), so ±32m safely represent missing bounds.
    limit = 32*m
    valid = []
    for left in prefixes(m):
        right = [sum(i < n for n in left) for i in range(m)]
        s = [4*(i+1)+r*left[i]-(4-r)*right[i] for i in range(m)]
        gaps = tuple(y-x for x, y in zip(s, s[1:]))
        assert min(gaps) >= 4
        low, high = -limit, limit
        for i in range(m):
            for j in range(i):
                distance = s[i]-s[j]
                if j < left[i]:
                    high = min(high, distance)
                else:
                    low = max(low, distance)
        if low >= high:
            continue

        # An interior representative for a whole open interval,
        # in doubled quarter units. Zero is a right-hand limit.
        offset = max(low, 0)+high
        for i, step in enumerate(gaps):
            a, b = 2*s[i], 2*s[i+1]
            from_left = sum(a < 2*x+offset < b for x in s)
            from_right = sum(a < 2*x-offset < b for x in s)
            assert step == 4+r*from_left+(4-r)*from_right
        valid.append((low, high, gaps))

    reach = 0
    for low, high, _ in sorted(valid):
        assert low < reach
        reach = max(reach, high)
    assert reach == limit
    return valid


def spacings(misses):
    for m in range(2, 9):
        earlier = {}
        for r in (1, 2, 3):
            patterns = gaps_for(m, r)
            for j in range(4*m+1):
                x = 2*j
                rows = [(min(x-low, high-x), steps)
                        for low, high, steps in patterns if low < x < high]
                assert rows and len(set(s for _, s in rows)) == len(rows)
                flat = sorted(s[0] for _, s in rows if len(set(s)) == 1)
                expected = []
                if x < 8:
                    expected.append(8)
                if x > 4*(m-1):
                    expected.append(4)
                if m % 2 and r == 2 and 3*(m-1) < x < 3*(m+1):
                    expected.append(6)
                assert flat == sorted(expected)
                if x <= 4:
                    assert len(rows) == 1 and flat == [8]
                if x >= 8*(m-1):
                    assert len(rows) == 1 and flat == [4]
                best = max(margin for margin, _ in rows)
                choice = min(s for margin, s in rows if margin == best)
                stats = len(rows), len(flat), F(best, 4)
                if r == 3:
                    assert earlier[j] == stats
                elif r == 1:
                    earlier[j] = stats
                if best < 2:
                    misses.append(("clearance", m, r, j))
                yield m, F(r, 4), F(j, 2), *stats, "+".join(map(str, choice))


@cache
def coefficients(a):
    # Form moments exactly before rounding the signed coefficients.
    b = (1+a**3)/2
    h = 1-b
    moment = 1-a
    weight = F(1)
    values = []
    for j in range(ORDER+1):
        if j:
            moment = (1-a*(-1)**j-3*j*b*moment/h)/(3*j+1)
            weight *= F(1-2*j, 2*j)
        y = SCALE*moment*weight
        values.append((y//1, -(-y//1)))
    return b, h, values


def root(x):
    n = isqrt(x*SCALE**2//1)
    assert n*n <= x*SCALE**2 < (n+1)**2
    return n


def segment(k, u, a):
    b, h, terms = coefficients(a)
    ratio = h/(u+b)
    assert 0 < ratio <= F(7, 9)
    n, d = ratio.numerator, ratio.denominator
    lo = hi = 0
    for small, large in reversed(terms):
        lo = small+lo*n//d
        hi = large-(-hi*n//d)
    factor = root(2**k/(u+b))
    assert lo > TAIL
    return (lo-TAIL)*factor, (hi+TAIL)*(factor+1)


@cache
def evaluate(index):
    t = F(index, GRID)
    u = t*t
    lo = hi = k = 0
    while True:
        final = 4*u >= 1
        small, large = segment(k, u, F(0) if final else F(1, 2))
        lo += small
        hi += large
        if final:
            break
        k += 1
        u *= 8
    assert k <= 16
    j0 = F(lo, SCALE**2), F(hi, SCALE**2)
    s = root(1+t*t)
    j3 = tuple(F(2, 5)*(F(s+i, SCALE)-t*t*j0[1-i]) for i in (0, 1))
    for a, b in j0, j3:
        assert 0 < a <= b < a+F(1, 10**15)
    c = tuple(F(4, 5)+2*y for y in j3)
    z = tuple(2*j0[i]/c[1-i] for i in (0, 1))
    value = tuple(c[i]**2*(1+z[i]*t*t)/2 for i in (0, 1))
    assert 0 < value[0] <= value[1] < value[0]+F(1, 10**12)
    return z, value


@cache
def cost(z):
    low, high = GRID//2**24, 64*GRID
    assert evaluate(low)[0][0] > z > evaluate(high)[0][1]
    while high-low > 1:
        mid = (low+high)//2
        left, right = evaluate(mid)[0]
        if left > z:
            low = mid
        else:
            assert right < z
            high = mid
    a, b = evaluate(low), evaluate(high)
    assert a[0][0] > z > b[0][1]
    return low, (a[1][0], b[1][1])


def round6(pair):
    x, y = (v*10**6+F(1, 2) for v in pair)
    assert x <= y and x//1 == y//1
    return x//1


def costs(misses):
    for m in (2, 3, 4, 8):
        previous = None
        for z in SPACINGS:
            a, one = cost(z)
            b, compressed = cost(m*z)
            many = tuple(m*m*x for x in compressed)
            ratio = many[0]/one[1], many[1]/one[0]
            assert m < ratio[0] <= ratio[1] < m*m
            assert compressed[1] < one[0]
            if previous:
                assert previous[0][0] > one[1]
                assert previous[1][0] > compressed[1]
                assert previous[2][1] < ratio[0]
            previous = one, compressed, ratio
            if z == F(1, 16) and ratio[1] >= F(6*m, 5):
                assert ratio[0] >= F(6*m, 5)
                misses.append(("small z", m))
            if z == F(25, 16) and ratio[0] <= F(3*m*m, 4):
                assert ratio[1] <= F(3*m*m, 4)
                misses.append(("crossover", m))
            if z == 8 and ratio[0] <= F(99*m*m, 100):
                assert ratio[1] <= F(99*m*m, 100)
                misses.append(("large z", m))
            yield m, z, round6(one), round6(compressed), round6(many), round6(ratio), a, b


def save(file, header, records, expected):
    rows = list(records)
    assert len(rows) == expected
    with (BASE/file).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    misses = []
    save("spacings.csv", "m right lambda solutions equal clearance gaps4", spacings(misses), 441)
    save("costs.csv", "m z F6 compressed6 cost6 ratio6 t_low t_compressed_low", costs(misses), 28)
    print("343 multiple-loop costs and reflected encounters. Misses", misses)
