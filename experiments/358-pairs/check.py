"""Check the mask floors by cell integrals and count reports by direct indexing."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT = 10**72


def pi():
    a = sum(F(4*(-1)**k, (2*k+1)*m**(2*k+1)) for k in range(128) for m in (2, 3))
    b = a + sum(F(4, 257*m**257) for m in (2, 3))
    return F(floor(a*UNIT), UNIT), F(ceil(b*UNIT), UNIT)


PI = pi()


def root(x):
    k = isqrt(floor(x*UNIT**2))
    a, b = F(k, UNIT), F(k+1, UNIT)
    assert a*a <= x < b*b
    return a, b


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def times(a, b):
    endpoints = [x*y for x in a for y in b]
    return min(endpoints), max(endpoints)


def divide(a, b):
    assert b[0] > 0
    return times(a, (1/b[1], 1/b[0]))


def scale(x, a):
    return (x*a[0], x*a[1]) if x >= 0 else (x*a[1], x*a[0])


def cosine_beta():
    def difference(c):
        return 16*(1-c*c)*(1-c)**2-9*(1+2*c)**4

    left, right = F(0), F(1)
    while right-left > F(1, UNIT):
        mid = (left+right)/2
        if difference(mid) > 0:
            left = mid
        else:
            right = mid
    assert difference(left) > 0 > difference(right)
    return left, right


def count_pairs(word, lag):
    length = len(word)
    ring = word+word
    alt = (2*lag+1) % length
    counts = [0]*8
    for start, bit in enumerate(word):
        if bit == "1":
            j = 2+(ring[start+lag] == "1")
            counts[j] += 1
            counts[4+j] += 1
        else:
            counts[ring[start+lag] == "1"] += 1
            counts[4+(ring[start+alt] == "1")] += 1
    assert sum(counts[:4]) == sum(counts[4:]) == length
    return counts


def check_pairs(n, c, d, rows):
    moved = list(c)
    first, empty = (moved.index(x) for x in ("1", "0"))
    moved[first], moved[empty] = moved[empty], moved[first]
    control = "".join(moved)
    assert control.count("1") == 3*n//2
    sums = [0]*4
    answer = -1
    for lag in range(3*n):
        counts = count_pairs(c, lag)
        assert count_pairs(d, lag) == counts
        assert next(rows) == list(map(str, [n, lag, *counts])), (n, lag)
        for i in range(4):
            sums[i] += counts[i]
        if answer < 0 and count_pairs(control, lag)[:4] != counts[:4]:
            answer = lag
    assert sums == [c.count(x)*c.count(y) for x, y in product("01", repeat=2)]
    return answer


def moment(word):
    length = len(word)
    q = length//8
    values = [12*int(x)-6 for x in word+word]
    return sum(F(sum(values[i:i+q]), q)**3 for i in range(length))/length


def check_triples(c, d, scores):
    length = len(c)
    q = length//8
    data = [[int(x) for x in w+w] for w in (c, d)]
    interval = point = 0
    patterns = list(product((0, 1), repeat=3))
    for i, j, k in product(range(q), repeat=3):
        histograms = []
        for label, word in enumerate(data):
            hist = [0]*8
            for start in range(length):
                hist[4*word[start+i]+2*word[start+j]+word[start+k]] += 1
            histograms.append(hist)
            for (x, y, z), count in zip(patterns, hist, strict=True):
                report = (2*x-1)*(2*y-1)*(2*z-1)
                interval += count*((report > 0) == label)
                for value in (report, -1):
                    point += count*((value > 0) == label)
        for skip in range(3):
            remaining = [{} for _ in histograms]
            for counts, table in zip(histograms, remaining, strict=True):
                for pattern, count in zip(patterns, counts, strict=True):
                    pair = pattern[:skip]+pattern[skip+1:]
                    table[pair] = table.get(pair, 0)+count
            # The best rule picks the more frequent label at each observed pair.
            best = sum(max(remaining[0][b], remaining[1][b]) for b in product((0, 1), repeat=2))
            assert best == length
            for table in remaining:
                table[(0, 0)] += length
            assert sum(max(table[b] for table in remaining) for b in remaining[0]) == 2*length
    total = 2*length*q**3
    assert scores == (F(interval, total), F(point, 2*total))


def margins():
    p, q = PI
    r, s = root(2)
    assert F(314, 100) < p < q < F(22, 7)
    assert F(707, 500) < r < s < F(3, 2)
    # Expand the squared pulse directly.
    avg = F(10, 4)-F(15, 5)+F(6, 6)
    avg2 = F(100, 7)-F(300, 8)+F(345, 9)-F(180, 10)+F(36, 11)
    assert avg == F(1, 2) and avg2 == F(181, 462)
    assert 4*q*(48**2*avg2/4-2*6*48*avg/4+36) < 2500
    assert 10*q < 32 and 18*p > 32
    radius = F(9, 2)
    assert r*(radius-2)*((radius**2+2*radius+4)/3-1) > 32
    mass = F(11, 2)
    for m, cap in ((mass, F(501, 16)), (0, 61)):
        for rad in (0, radius+F(1, 100)):
            for factor in (1, 3):
                assert abs(F(17, 16)+m*m-factor*rad**2) <= cap
    growth = F(26, 10)
    assert 2*mass*(growth+F(1, 4)) > F(501, 16)
    assert (growth+F(1, 4))*22 > 61
    assert 1+4*q*mass < 4*mass**2
    assert 91*2*(F(1, 3)+F(1, 81)) > 24*growth
    assert 21*8*q < 528 and 45*528*16384 < 2**(120-91)
    assert F(528, 2**120) < F(1, 16384) < F(1, 100)
    exponential = F(1)
    for i in range(10, 0, -1):
        exponential = 1+4*exponential/i
    assert exponential > 54 and 54**3 > 150000
    assert root(8*q)[1]*(root(5000)[1]+8) < 480
    assert F(2500, 150000)+F(120, 16384)+20*q/16384**3 < F(42, 1000)
    assert 42*8*108 == 36288 and 2*36288 == 72576
    assert F(192*207, 500)*F(7, 22)**3 > F(5, 2)+F(72576, 2**21)
    for divisor, bound in ((864, 5028), (1728, 5014)):
        assert F(1, 2)+F(5, 2*divisor) > F(bound, 10000)
    # 192/(sqrt(2)+1) equals 192 times (sqrt(2)-1).
    return 192/((s+1)*q**3), 192/((r+1)*p**3)


@cache
def quadrant(angle):
    """Sine and cosine at π times angle. Bound argument error by slope one."""
    assert 0 <= angle <= F(1, 2)
    x = floor(UNIT*angle*PI[0])
    slack = ceil(UNIT*angle*PI[1])-x

    def series(parity):
        # Enclose positive term sizes as integers scaled by UNIT.
        low = high = x if parity else UNIT
        a = b = 0
        for k in range(48):
            if k % 2:
                a, b = a-high, b-low
            else:
                a, b = a+low, b+high
            j = 2*k+parity
            divisor = UNIT**2*(j+1)*(j+2)
            low, high = low*x*x//divisor, -(-high*x*x//divisor)
        # The next term has positive sign and the remaining sizes decrease.
        assert 0 <= low <= high <= 1
        return F(a-slack, UNIT), F(b+high+slack, UNIT)

    return series(1), series(0)


def trig(angle):
    q = floor(2*angle)
    s, c = quadrant(angle-F(q, 2))
    return ((s, c), (c, scale(-1, s)), (scale(-1, s), scale(-1, c)),
            (scale(-1, c), s))[q % 4]


def check_bits(n, d, bits):
    c = cosine_beta()
    a, b = F(2*d-3, 3*n), F(2*d+3, 3*n)
    assert d % 3 == 2 and 0 <= a < b <= 1
    assert trig(a)[1][0] > c[1] and trig(b)[1][1] < c[0], ("shift", n)
    s = root(1-c[1]**2)[0], root(1-c[0]**2)[1]
    c2 = add(scale(2, times(c, c)), (-1, -1))
    s2 = scale(2, times(c, s))

    def sinc(l):
        return divide(trig(F(l, n))[0], scale(F(l, n), PI))

    # Average the two real harmonics at the midpoint, each with its sinc.
    # The squared modulus of 2+exp(iθ) is 5+4 cos θ.
    f = divide(scale(F(1, 2), sinc(1)), add((5, 5), scale(4, c)))
    g = divide(scale(F(1, 4), sinc(2)), add((5, 5), scale(4, c2)))
    weights = (times(f, add((2, 2), c)), times(f, s),
               times(g, scale(-1, s2)), times(g, add((2, 2), c2)))
    assert len(bits) == n and set(bits) == {"0", "1"}
    count = 0
    total = F(0), F(0)
    for j, bit in enumerate(bits, 1):
        midpoint = F(2*j-1, n)
        cell = F(1, 2), F(1, 2)
        for weight, value in zip(weights, trig(midpoint)+trig(2*midpoint), strict=True):
            cell = add(cell, times(weight, value))
        assert 0 < cell[0] <= cell[1] < 1
        total = add(total, cell)
        count += int(bit)
        if j < n:
            assert count < total[0] <= total[1] < count+1, ("floor", n, j)
    # Exact full-period integral. Also check that summing all cells encloses it.
    assert total[0] <= count == n//2 <= total[1]


def inverse_masks(n, row):
    saved, shift, bits, left, right = row
    d = int(shift)
    assert saved == str(n) and shift == str(d)
    check_bits(n, d, bits)
    for mask, offsets in ((left, (0, 1, d)), (right, (0, -d, -1))):
        assert len(mask) == 3*n and mask.count("1") == 3*n//2
        for i, mark in enumerate(mask):
            base = i-offsets[i % 3]
            assert base % 3 == 0 and mark == bits[(base//3) % n]
    return left, right


def read(name, fields, count):
    with (ROOT/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        rows = list(reader)
    assert len(rows) == count
    return iter(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    masks = read("masks.csv", "N d b C D", 7)
    windows = read("windows.csv", "N i n00 n01 n10 n11 a00 a01 a10 a11", 6096)
    bounds = read("bounds.csv", "N R_C R_D intervals points control_lag", 7)
    low, high = margins()
    misses = []
    for power in range(4, 11):
        n = 2**power
        c, d = inverse_masks(n, next(masks))
        lag = check_pairs(n, c, d, windows)
        x, y = moment(c), moment(d)
        tolerance = F(36288, n)
        assert -low-tolerance <= x <= -high+tolerance
        assert abs(y) <= tolerance and y-x >= high-2*tolerance
        # Conditional success given each of the two possible labels.
        interval = ((1-x/216)/2 + (1+y/216)/2)/2
        scores = interval, (interval+F(1, 2))/2
        if n <= 64:
            check_triples(c, d, scores)
        expected = list(map(str, [n, x, y, *scores, lag]))
        assert next(bounds) == expected, (n, expected)
        for label, passed in (("moved mark", lag >= 0),
                              ("positive gap", n < 64 or y > x),
                              ("gap above 5/2", n < 256 or 2*y > 2*x+5)):
            if not passed:
                misses.append((n, label))
        if details:
            print("N", n, "gap", y-x, "scores", *scores, "control lag", lag)
    assert all(next(rows, None) is None for rows in (masks, windows, bounds))
    print("358 checked 7 mask pairs, 6096 lags, 7 score rows and analytic margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
