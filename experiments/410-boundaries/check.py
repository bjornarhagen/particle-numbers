"""Check signs trigonometrically and rebuild profiles in energy order."""
import argparse
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 1_000_000_000
MICRO = Q(1, 1_000_000)
PRECISION = 10**60


def read(name, headers, length):
    raw = (BASE/name).read_bytes()
    lines = raw.decode("ascii").splitlines()
    assert lines[0] == headers and len(lines) == length+1
    rows = []
    for line in lines[1:]:
        values = tuple(int(x) for x in line.split(","))
        assert len(values) == headers.count(",")+1
        rows.append(values)
    canonical = [headers]+[",".join(map(str, row)) for row in rows]
    assert raw == ("\n".join(canonical)+"\n").encode("ascii")
    return rows


def square_root(value):
    x = Q(value)
    assert x >= 0
    target = x.numerator*PRECISION**2
    l, r = 0, (1+x.numerator//x.denominator)*PRECISION
    while l+1 < r:
        k = (l+r)//2
        if k*k*x.denominator <= target:
            l = k
        else:
            r = k
    assert l*l*x.denominator <= target < r*r*x.denominator
    if l*l*x.denominator == target:
        r = l
    return Q(l, PRECISION), Q(r, PRECISION)


def circle():
    a = sum(Q(4*(-1)**j, (2*j+1)*d**(2*j+1)) for d in (2, 3) for j in range(100))
    b = a+sum(Q(4, 201*d**201) for d in (2, 3))
    low, high = Q((a*PRECISION)//1, PRECISION), Q(-((-b*PRECISION)//1), PRECISION)
    assert 0 < (high-low)*2**155 < 1
    return low, high


PI = circle()


def sign(k, m, target):
    assert Q(1, 16) <= k <= Q(1, 4)
    angles = sorted(((16*k-2*m+1)*p-target*MICRO)/2 for p in PI)
    x = Q((angles[0]*PRECISION)//1, PRECISION)
    assert -Q(1, 2) < x <= angles[0] <= angles[1] < Q(1, 2)
    # Degree 47 Taylor bounds with a unit Lipschitz estimate for both functions.
    pad = angles[1]-x+Q(1, 2**48*factorial(48))
    assert pad*2**150 < 1
    sine = sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(24))
    cosine = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(24))
    assert cosine-pad > 0
    lo, hi = square_root(2*k*k/(1-3*k*k))
    if sine+pad < lo*(cosine-pad):
        return -1
    assert sine-pad > hi*(cosine+pad)
    return 1


def adjacent(integer, interval, upper):
    x, y = [z*UNIT for z in interval]
    if upper:
        assert integer-1 < x <= y <= integer
    else:
        assert integer <= x <= y < integer+1


def dips():
    rows = read("dips.csv", "m,j,lo35,hi35,radius9,energy9", 4)
    for index, (m, j, h, g, r, e) in enumerate(rows):
        assert (m, j) == (index//2+1, 64*(index % 2)-32)
        assert g == h+1
        bounds = [Q(i, 2**35) for i in (h, g)]
        assert [sign(k, m, j) for k in bounds] == [-1, 1]
        k = bounds[index % 2]
        adjacent(r, square_root(2*k*k), j > 0)
        bulk = 4*(1-(1-k*k)**2)
        loss = square_root(8*(1-3*k*k)/9)
        adjacent(e, [bulk*p+x+j*MICRO for p, x in zip(PI, loss)], j > 0)
    return {m: tuple(row[-2:] for row in rows if row[0] == m) for m in (1, 2)}


def endpoint(bounds, upper):
    n = -((-bounds[1]*UNIT)//1) if upper else (bounds[0]*UNIT)//1
    adjacent(n, bounds, upper)
    return n


def levels(tested):
    def uniform(m):
        square = 1-Q(m*m, 64)
        length = square_root(square)
        energy = [4*p*(1-square**2) for p in PI]
        return tuple(endpoint(bounds, upper) for bounds in (length, energy)
                     for upper in (False, True))

    def varying(m):
        (r, x), (s, y) = tested[m]
        return r, s, x, y

    real = square_root(Q(32, 9))
    wave = (0, 0, endpoint([v-64*MICRO for v in real], False),
            endpoint([v+64*MICRO for v in real], True))
    return [uniform(0), uniform(1), varying(1), uniform(2), varying(2), wave]


def boundary(level, m, sign0, l, desired):
    if level in (0, 1, 3):
        return 0
    return int(level > 2*abs(l) or (m == l and sign0 == desired))


def states(cost, bad):
    expected = []
    signed = (-1, 1)
    counts = {(l, d): 0 for l in (-2, -1, 1, 2) for d in signed}
    kind = (0, 0, 1, 0, 1, 2)
    winding = (0, 1, 1, 2, 2, 0)
    for index, values in enumerate(cost):
        for sign0 in signed:
            options = sorted({winding[index], -winding[index]})
            for m in options:
                for position in ((0,) if kind[index] == 0 else (0, 1)):
                    mask = {key: boundary(index, m, sign0, *key) for key in counts}
                    for key in counts:
                        counts[key] += mask[key]
                    expected.append((kind[index], m, position, sign0, *values,
                                     mask[1, 1], mask[2, 1]))
    saved = read("states.csv", "type,m,position,sign,rlo9,rhi9,elo9,ehi9,one,two", 30)
    assert sorted(expected) == saved
    for key, n in counts.items():
        if n != {1: 14, 2: 6}[abs(key[0])]:
            bad.append(("boundary", key))
    return [sum(row[6:8] == pair[2:] for row in saved) for pair in cost]


def controls():
    p, q = PI
    low, high = square_root(2)
    assert Q(157, 50) < p < q < Q(22, 7)
    for t, n, target in ((Q(7, 10), 4, 2), (Q(2), 6, 7), (Q(31, 5), 16, 476)):
        estimate = Q(1)
        for j in range(n, 0, -1):
            estimate = 1+t*estimate/j
        assert estimate > target
    assert 7**8 > 4_000_005
    cap = Q(117, 50)
    assert cap < 4*p/5 and Q(94, 100)**2 < Q(89, 100)
    assert 89**2 < 8000 and 2*100 < Q(9, 4)*89
    assert 4*p*(1-Q(55, 64)**2) > cap
    x = Q(47, 50)
    assert low*x*(1-x*x/3) > Q(93, 100) and 27*39**2 > 40000
    for periods, m in ((1, 3), (2, 3), (3, 2), (4, 2)):
        factor = p*m-Q(9*periods, 4)
        j = Q(89*(2*m-periods), 1600) if factor >= 0 else Q(39, 100)
        assert Q(93*periods, 100)+factor*j > cap

    def top(v):
        return square_root(v)[1]

    assert 12*top(Q(111, 89))+top(Q(200, 89)) < 16
    assert Q(13, 16)-MICRO/2 > Q(81, 100)
    assert high*(Q(125, 128)+Q(70, 9)) < 16
    assert 2*high*(Q(124, 19)+Q(35, 16)) < 25 < 8*p
    assert Q(15, 16)-MICRO/2 > Q(93, 100)
    assert 4-Q(150, 93) > 2
    assert q*high*Q(4, 15)*(top(Q(16, 15))+Q(10, 3)) < 6
    assert p*(16-top(Q(32, 15))) > 45
    assert 12*q*top(1+Q(100, 93)*MICRO) < 45

    # Losses from the weight, phase factor and plateau.
    assert 16 < 18*Q(9, 10) and 9+q*top(32) < 29*Q(15, 16)
    assert top(2+Q(200, 93)*MICRO) < Q(144, 100)
    assert Q(50, 93) < Q(27, 50) and 5*q*Q(27, 50) < 9
    assert top(Q(1, 8)) < 2*Q(9, 10)**3
    assert 10+Q(18, 25)*29 < 32
    assert max(9*high, 4*q) < 13 and high*Q(14, 27) < 1
    assert 16*p-2*high*Q(32, 27) > 45
    assert 15*p > 2*high*Q(10, 9)
    # T(B) and the lower bound on the derivative of its integral.
    assert top(Q(160, 9))+top(20) < 16
    assert 4*q*top(Q(20, 81))*Q(10, 99) < Q(7, 10)
    assert low*p*Q(7, 24) > Q(6, 5)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    controls()
    missed = []
    cost = levels(dips())
    counts = states(cost, missed)
    assert cost[0] == (UNIT, UNIT, 0, 0)
    if counts != [2, 4, 8, 4, 8, 4]:
        missed.append("multiplicity")
    ranges = ((0, 0), (38, 40), (104, 106), (150, 160), (185, 188), (188, 190))
    for i, (a, b, e, f) in enumerate(cost):
        if details:
            print("level, multiplicity, minimum and energy in 10^-9", i, counts[i], a, b, e, f)
        lo, hi = ranges[i]
        if i and not lo*UNIT < 100*e <= 100*f < hi*UNIT:
            missed.append(("energy", i))
        if i and e <= cost[i-1][-1]:
            missed.append(("separation", i))
        if i in (2, 4):
            l, r = {2: (9, 10), 4: (27, 29)}[i]
            if not l*UNIT < 100*a < 100*b < r*UNIT:
                missed.append(("radius", i))
            if b-a >= 3*UNIT*MICRO or f-e >= 90*UNIT*MICRO:
                missed.append(("widths", i))
    gaps = [Q(u-v, UNIT) for u in cost[5][2:] for v in cost[4][2:]]
    if not Q(1, 100) < min(gaps) <= max(gaps) < Q(1, 25):
        missed.append("gap")
    print("410 checked four root brackets and thirty profiles.")
    print("410 misses", missed)


if __name__ == "__main__":
    main()
