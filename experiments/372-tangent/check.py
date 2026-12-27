"""Check tangent decisions with coefficient corners and adjacent root signs."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MICRO = 10**6


def identities():
    for g in range(1, 6):
        # Lambda is one. Weight each exponential by its Laplace integral.
        constant, first, second = F(1), F(1, 1+g), F(1, 1+2*g)
        cc = constant
        cb = (2*constant-2*first)/g
        bb = (constant-2*first+second)/(g*g)
        assert (cc, cb, bb) == (1, F(2, 1+g), F(2, (1+g)*(1+2*g)))
    for d2, y in product((1, 2), repeat=2):
        b2 = 2*d2
        assert 2*(3*d2+y)-3*b2 == 2*y


def margins():
    assert 142+686 < 1000 and 142+2*686 < 2000
    assert 10**7*6*MICRO == 6*10**13
    # All three integrals are in millionths.
    center = F(78, 1000)
    seam = 78*(F(16, 5000)+F(2, 25)*(1+F(2, 5000)))
    wings = F(12*1000, 25*685)
    assert center+seam+wings < 8
    assert 26*16**2 < (30*F(25, 8)-8)**2
    assert 16**2*F(5, 2) < 16**2*F(8, 5)**2 < (12*F(25, 8)-8)**2
    assert 450814567*2 < 10**9 and 3*3 < 4*2**2
    assert F(25, 8)*F(1, 4)/2 == F(25, 64) and 25*32 > 3*256


def b_bound(square, up):
    n = 10**9
    x = square*n*n
    a, b = 0, n
    assert a*a < x < b*b
    while a+1 < b:
        mid = (a+b)//2
        if mid*mid <= x:
            a = mid
        else:
            b = mid
    return F(b if up and a*a != x else a, n)


def corners():
    k = [F(n, 2**30) for n in (151566170, 151566898)]
    y = [F(n, 10**9) for n in (450798566, 450814567)]
    squares = [1-3*x*x for x in k]
    b = [b_bound(min(squares), False), b_bound(max(squares), True)]
    assert min(k) > F(141, 1000) and max(k) < F(142, 1000)
    assert min(squares) > 2*F(685, 1000)**2
    assert max(squares) < 2*F(686, 1000)**2
    assert 0 < min(b) < max(b) < 1

    def extrema(values):
        items = list(values)
        return min(items), max(items)

    line = extrema(4*i*x/(u*(3*q+2*z))
                   for i, x, u, q, z in product(k, y, b, squares, y))
    a = extrema(x+F(err, MICRO) for x, err in product(line, (-30, 30)))
    v = extrema(i*x+u/2+F(err, MICRO)
                for i, x, u, err in product(k, line, b, (-12, 12)))
    c = extrema(x*(2+t)/2 for x, t in product(a, y))
    result = list(product(a, v, c))
    for x, t, z in result:
        assert 6 < x*100 < 8 and 49 < t*100 < 50 and 7 < z*100 < 10
        assert 100*(x+z+2*t) > 98 and 100*(x+z-2*t) < -80
    return result


def read(name, fields, size):
    with (ROOT/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        data = list(reader)
    assert len(data) == size
    return data


def verify_roots(box, misses, details):
    data = read("thresholds.csv", "index lower6 upper6 width6", 2)

    def end(n, which):
        return which(a*MICRO**2-2*b*n*MICRO+c*n*n for a, b, c in box)

    for i, row in enumerate(data, 1):
        idx, lo, hi, gap = map(int, row)
        assert idx == i and gap == hi-lo > 0
        if i == 1:
            assert 0 < lo < hi < MICRO
            assert end(lo, min) >= 0 > end(lo+1, min)
            assert end(hi-1, max) > 0 >= end(hi, max)
            if lo*100 <= 7*MICRO or hi*100 >= 8*MICRO:
                misses.append("first root location")
            if gap*10_000 >= MICRO:
                misses.append("first root width")
        else:
            assert MICRO < lo < hi
            assert end(lo, max) <= 0 < end(lo+1, max)
            assert end(hi-1, min) < 0 <= end(hi, min)
            if lo <= 11*MICRO or hi >= 12*MICRO:
                misses.append("second root location")
            if gap*50 >= MICRO:
                misses.append("second root width")
        if details:
            print("root", i, "bracket in millionths", lo, hi)


def limits(box, left, right, cut):
    # Complete the square. Distances are measured from -b/c in units of 1/c.
    values = []
    for a, b, c in box:
        start, stop = b+c*left, b+c*right
        near = max(0, start, -stop)
        far = max(abs(start), abs(stop))
        values.extend(a+(d*d-b*b)/c for d in (near, far))
    lo, hi = min(values), max(values)
    decision = 1 if lo > cut else -1 if hi < -cut else 0
    return lo, hi, decision


def verify_directions(box, misses, details):
    header = "m low high decision low_error high_error decision_error"
    data = read("directions.csv", header, 513)
    exact, noisy = Counter(), Counter()
    for m, row in enumerate(data, -256):
        s = F(m, 16)
        x, y, decision = limits(box, s, s, 0)
        u, v, with_error = limits(box, F(25*m-4, 400), F(25*m+4, 400), F(1, 4))
        assert row == list(map(str, (m, x, y, decision, u, v, with_error)))
        assert u <= x <= y <= v and with_error in (0, decision)
        if m in (-16, 16):
            assert decision == with_error and m*decision == 16
        if not m and (decision != 1 or with_error):
            misses.append("phase only")
        exact[decision] += 1
        noisy[with_error] += 1
    if exact[0] >= 2:
        misses.append("exact undecided")
    if noisy[1] < 301:
        misses.append("survival")
    if noisy[-1] < 161:
        misses.append("loss")
    if noisy[0] not in range(10, 31):
        misses.append("undecided")
    if details:
        print("exact", dict(exact), "with errors", dict(noisy))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    identities()
    margins()
    box = corners()
    misses = []
    verify_roots(box, misses, details)
    verify_directions(box, misses, details)
    print("372 checked 2 root intervals, 513 slopes, identities and margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
