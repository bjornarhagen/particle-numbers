"""Regenerate physical fields and independently enclose the turning point."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**48
D = 10**4*SCALE
DEG = 28
NS = 250000000
BASE = 1 << 640


def read(path, header):
    with (ROOT/path).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        return [tuple(map(int, row)) for row in table]


def estimates():
    a = F(1, 10000)
    gamma = F(".998")
    assert 2*(1-2*F(".2501")) > gamma**2
    assert F("1.501")+2*F("1.251") < F("4.01")
    cost = F("4.01")*(10*a+25*a*a)
    assert cost/(2*gamma) < F(".00202") and F(".00202")*1433 < 3
    assert 2*(1+4*a)*F("1.733")*(8+16*a) < 30
    defect = F(1, 10**19)
    assert 27*1433*defect < F(1, 10**12)
    source = defect+30*F(4, 10**9)
    assert 27*1433*source < F(".005")
    assert F("2.502")+cost < 3
    assert 3*F(".005")/gamma+source < F(".016")
    assert F(2, 3)*(1+5*a)*F("1.501")*(10+25*a) < 11
    assert 11*F(2, 10**9)+F(1, 10**12) < F(4, 10**8)


def step(values, p, q):
    # Build actual fields multiplied by D. No scaled deficit recurrence.
    a, b = list(values[:2]), list(values[2:])
    f, g = [], []
    for j in range(DEG-1):
        u = sum(a[i]*a[j-i] for i in range(j+1))
        v = sum(b[i]*b[j-i] for i in range(j+1))
        c = (q-2*p)*D*D if not j else 0
        f.append(c-(q-p)*u+p*v)
        g.append(c-q*v+2*p*u)
        den = 16*q*D*D*(j+1)*(j+2)
        for x, y in ((a, f), (b, g)):
            result, rem = divmod(sum(x[i]*y[j-i] for i in range(j+1)), den)
            x.append(result+int(rem*2 >= den))
    return a, b


def diff(poly):
    return [i*poly[i] for i in range(1, len(poly))]


def defect(a, b, p, q):
    # Evaluate at a large integer, then separate centered coefficients.
    def pack(poly):
        return sum(x << (640*j) for j, x in enumerate(poly))

    def norm(value):
        result = 0
        for _ in range(3*DEG+1):
            digit = (value+BASE//2) % BASE-BASE//2
            result += abs(digit)
            value = (value-digit)//BASE
        assert value == 0
        return result

    x, z = pack(a), pack(b)
    u, v = D**2-x*x, D**2-z*z
    scale = 16*q*D**2
    first = x*((q-p)*u-p*v)-scale*pack(diff(diff(a)))
    second = z*(q*v-2*p*u)-scale*pack(diff(diff(b)))
    return 2*norm(first)+norm(second)


def evaluate(poly, t):
    return F(4*sum(x*t**i*NS**(DEG-1-i) for i, x in enumerate(poly)),
             3*SCALE*NS**(DEG-1))


def bracket(index, a, b, speed, window):
    left, right, lo, hi = window
    left -= NS*index
    right -= NS*index
    assert 0 <= left < right <= NS and right-left == 3
    assert evaluate(speed, left) > F(1, 10**10)
    assert evaluate(speed, right) < -F(1, 10**10)
    assert evaluate(speed, left+1) > 0 >= evaluate(speed, right-1)
    y = diff([x-z for x, z in zip(a, b)])
    marker = evaluate(y, left+1)*10**8
    assert lo+4 <= marker < hi-4 and hi-lo == 9


def certificate(code, p, q, blocks, window, details):
    assert 16*q*D**2*DEG*(DEG-1)*4*SCALE + (
        (D+4*SCALE)*q*(D**2+2*(D+4*SCALE)**2)) < BASE//2
    values = D+2*SCALE, 0, D-SCALE, 0
    events = 0
    for j, row in enumerate(blocks):
        size = residual = signed = curved = peaks = minima = 0
        for t in range(128*j, min(5731, 128*(j+1))):
            a, b = step(values, p, q)
            for poly in (a, b):
                size = max(size, abs(poly[0]-D)+sum(map(abs, poly[1:])))
            assert size <= 4*SCALE
            residual = max(residual, defect(a, b, p, q))
            v = diff([2*x+z for x, z in zip(a, b)])
            x0, x1 = v[0], sum(v)
            assert 4*10**10*abs(x1) > 3*SCALE
            assert (4*10**10*abs(x0) > 3*SCALE if t else x0 == 0)
            acceleration = diff(v)
            if 80*(abs(x0)-sum(map(abs, v[1:]))) > 3*SCALE:
                assert x0*x1 > 0
                signed += 1
            else:
                assert 64*(abs(acceleration[0])-sum(map(abs, acceleration[1:]))) > 3*SCALE
                assert acceleration[0]*(x1-x0) > 0
                curved += 1
            if x0 >= 0 > x1:
                if events == 228:
                    bracket(t, a, b, v, window)
                events += 1
                peaks += 1
            minima += x0 < 0 < x1
            values = sum(a), sum(diff(a)), sum(b), sum(diff(b))
        den = q*D**2*SCALE
        assert residual*10**19 < den
        assert row == (code, j, -(-residual*10**30//den), -(-size//SCALE), signed,
                       curved, peaks, minima)
    assert 40*x1 < -3*SCALE and events == 229
    if details:
        print("Certified", code, "window", window, "maxima", events, flush=True)


def verify(details):
    estimates()
    tests = read("tests.csv", "id block defect size signed curved maxima minima")
    controls = read("controls.csv", "id numerator denominator left right low high")
    assert len(tests) == 180 and len(controls) == 4
    star = F(1, 4)+F(1, 2495236)
    assert (1+star)/(1-2*star) == F(721, 456)**2
    for i, (code, p, q, *window) in enumerate(controls):
        assert i == code
        expected = (star-F(1, 250000000), star-F(1, 500000000), F(625001, 2500000), star)
        assert (p, q) == (expected[i].numerator, expected[i].denominator)
        assert F(".2499") < expected[0] < expected[1] < expected[2] < star < F(".2501")
        certificate(i, p, q, tests[45*i:45*(i+1)], window, details)
    assert controls[0][-1] < -100 and all(row[-2] > 100 for row in controls[1:])
    print("630 verified 180 blocks and 4 marker enclosures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
