"""Independent physical-field recurrence and exact whole-polynomial defect."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**56
FIELD = SCALE*10000
DEN = 4*FIELD*FIELD*SCALE
TICK = 10**9
DEGREE = 32


def read(path, header):
    with path.open(newline="") as stream:
        raw = csv.reader(stream)
        assert next(raw) == header.split()
        data = [tuple(map(int, row)) for row in raw]
    assert all(len(row) == len(header.split()) for row in data)
    return data


def estimates():
    assert Q(3212*4, 2)*(12*Q(1, 10**4)+36*Q(1, 10**8)) < 8
    assert 3**8*3212*Q(1, 10**22) < Q(1, 10**12)
    assert Q(5, 2)+Q(".005") < 3
    assert Q("1.251")*(2*Q("4.12")**2+4)/4 < 12
    assert 48/Q(".499") < 100 and Q("1.15")**2 > Q("1.3")
    assert 4+(Q("1.15")*Q("1.251")*10)**2/(6*Q(5, 2)) < 25
    gap = Q(693, 10**6)
    for d in range(1, 512):
        k = isqrt(5*d*d//2)
        assert (k+gap)**2 < Q(5*d*d, 2) < (k+1-gap)**2
    x = Q("3.141")*gap
    assert x-x**3/6 > Q(".00217")
    # No coefficient can reach half the digit base in either residual.
    assert (64*FIELD**2*32*31*5*SCALE
            +(FIELD+5*SCALE)*(2*FIELD**2+6*(FIELD+5*SCALE)**2)) < 2**639


def targets(samples):
    def arctan(q):
        return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(48))

    unit = 10**24
    pi = Q(round(4*unit*(arctan(2)+arctan(3))), unit)
    w = Q(isqrt(5*unit**2//2), unit)
    assert Q("3.141") < pi < Q("3.142") and w < Q("1.582")
    largest = Q(0)
    for index, (n, t, y, v, c, u, bound) in enumerate(samples):
        assert index == n
        angle = 2*pi*(n*w-round(n*w))
        assert abs(angle) < 4
        a = sum((-1)**j*angle**(2*j)/factorial(2*j) for j in range(16))
        b = sum((-1)**j*angle**(2*j+1)/factorial(2*j+1) for j in range(15))
        largest = max(largest, abs(c/10**12-float(a)), abs(u/10**12+float(w*b)))
        assert abs(c-10**12*a) < 1 and abs(u+10**12*w*b) < 1
        squared = 5*(y*1000-c)**2+2*(v*1000-u)**2
        assert bound >= 73 and 5*10**6*(bound-73)**2 <= squared < 5*10**6*(bound-72)**2
    assert 2*Q(4**31, factorial(31))+Q(1, 10**18) < Q(1, 10**12)
    print("max diagnostic target difference", float(largest))


def next_segment(a0, a1, b0, b1):
    # Expand the full fields around their physical values. Each coefficient
    # of the degree-32 candidate is selected by nearest integer division.
    a, b, r, s = [a0, a1], [b0, b1], [], []
    for j in range(DEGREE-1):
        u = sum(a[i]*a[j-i] for i in range(j+1))
        v = sum(b[i]*b[j-i] for i in range(j+1))
        c = 2*FIELD**2 if j == 0 else 0
        r.append(c-3*u+v)
        s.append(c+2*u-4*v)
        denom = 64*FIELD**2*(j+1)*(j+2)
        for p, q in ((a, r), (b, s)):
            z, rem = divmod(sum(p[i]*q[j-i] for i in range(j+1)), denom)
            p.append(z+int(2*rem >= denom))
    return a, b


def diff(poly):
    return [k*poly[k] for k in range(1, len(poly))]


def defect(a, b):
    # Pack in balanced digits. The bound in estimates applies before
    # extracting each residual, including degrees 31 through 96.
    def encode(poly):
        value = 0
        for x in reversed(poly):
            value = (value << 640)+x
        return value

    def norm(value):
        out = 0
        for _ in range(97):
            shifted = value+2**639
            digit, value = shifted & (2**640-1), shifted >> 640
            out += abs(digit-2**639)
        assert value == 0
        return out

    x, z = encode(a), encode(b)
    f, g = FIELD**2-x*x, FIELD**2-z*z
    left = x*(3*f-g)-64*FIELD**2*encode(diff(diff(a)))
    right = z*(4*g-2*f)-64*FIELD**2*encode(diff(diff(b)))
    return 2*norm(left)+norm(right)


def dot(poly, t):
    # Here t is in units of 10^-9 in physical time relative to the step.
    return sum(x*(4*t)**j*TICK**(len(poly)-1-j) for j, x in enumerate(poly))


def inspect(index, a, b, targets, n):
    velocity = diff([2*u+v for u, v in zip(a, b, strict=True)])
    before, after = velocity[0], sum(velocity)
    floor = SCALE//10**11
    assert abs(after) > floor and (abs(before) > floor if index else not before)
    if abs(before)-sum(abs(x) for x in velocity[1:]) > floor:
        assert before*after > 0
        return False, 0
    change = diff(velocity)
    assert abs(change[0])-sum(abs(x) for x in change[1:]) > SCALE//100
    assert change[0]*(after-before) > 0
    if before*after > 0:
        return True, 0
    if after > 0:
        return True, -1
    tag, t, y, speed = targets[n][:4]
    assert tag == n
    offset = t-index*TICK//4
    if index:
        assert 10 < offset < TICK//4-10
        for sign in (-1, 1):
            assert -sign*dot(velocity, offset+10*sign) > floor*TICK**(DEGREE-1)
    else:
        assert offset == 0
    d = [x-z for x, z in zip(a, b, strict=True)]
    for poly, mult, reading in ((d, 1, y), (diff(d), 4, speed)):
        val = Q(mult*dot(poly, offset), 3*SCALE*TICK**(len(poly)-1))
        assert abs(val*TICK-reading) < 10
    return True, 1


def blocks(samples, controls, details):
    current = FIELD+2*SCALE, 0, FIELD-SCALE, 0
    peaks = troughs = 0
    for k, row in enumerate(controls):
        size = err = curves = top = low = 0
        for index in range(176*k, 176*(k+1)):
            a, b = next_segment(*current)
            size = max(size, *(abs(p[0]-FIELD)+sum(map(abs, p[1:])) for p in (a, b)))
            assert size <= 5*SCALE
            err = max(err, defect(a, b))
            curved, turning = inspect(index, a, b, samples, peaks)
            curves += int(curved)
            top += turning > 0
            low += turning < 0
            peaks += turning > 0
            troughs += turning < 0
            current = sum(a), sum(diff(a)), sum(b), sum(diff(b))
        assert err*10**22 < DEN
        assert row == (k, -(-err*10**36//DEN), -(-size//SCALE), 176-curves, curves, top, low)
        if details and k % 12 == 0:
            print(k, row, peaks, troughs, flush=True)
    assert peaks == 512
    print("maxima and minima", peaks, troughs)


def verify(details):
    source = ROOT/"peaks600.csv"
    if not source.exists():
        source = ROOT.parent/"600-beats"/"tests.csv"
    known = read(source, "a6 dk7 n t X Y velocity label margin")
    tests = read(ROOT/"tests.csv", "n t9 Y9 V9 c12 v12 deviation9")
    controls = read(ROOT/"controls.csv", "block defect amplitude sign curved maxima minima")
    assert len(tests) == 512 and len(controls) == 73
    assert [row[:4] for row in tests] == [(i, t, y, v) for a, k, i, t, x, y, v, j, s in known
                                           if a == 100 and not k]
    estimates()
    targets(tests)
    blocks(tests, controls, details)
    worst = max((row[-1], row[0]) for row in tests)
    assert worst[0]+1050000 < 2170000
    print("worst deviation, index, nominal pass", *worst, worst[0]+1050000 < 2170000)
    print("605 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
