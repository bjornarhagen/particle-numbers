"""Replay every swing by two-stage Gauss collocation."""

import argparse
import csv
from math import atan, cos, exp, floor, log, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MARK = exp(-5*pi/8)
HEADER = "n sign s returns first j m bit h b c count index decoded"


def integrate(n, steps):
    q = 1/sqrt((.4*n)**2-1.0625)
    du = pi/steps
    d = sqrt(3)/6
    cross = sin(2*d*du)
    g12 = (.25-d)*cross
    g21 = -(.25+d)*cross
    nodes = []
    for j in range(steps):
        l, r = (j+.5-d)*du, (j+.5+d)*du
        nodes.append((cos(l), sin(l), du*q*q*exp(-q*l/2),
                      cos(r), sin(r), du*q*q*exp(-q*r/2)))

    a, b = 1., -q
    peaks, troughs = [], []
    J = floor(4.7/(q*pi)-.5)
    for j in range(J+1):
        w = exp(-pi*j*q/2)
        if j:
            # Extremum of the local damped linear solution. Include
            # the leading nonlinear correction at this displacement.
            shift = atan((b-q*a/4)/(a+q*b/4))
            assert -4*q < shift < 0
            top = a*cos(shift)+b*sin(shift)-.5*q*q*w*a**3*shift**2
            peaks.append(w*exp(-q*shift/2)*top*top)
        for i, (c1, s1, w1, c2, s2, w2) in enumerate(nodes):
            v1, v2 = c1*a+s1*b, c2*a+s2*b
            # Self-projection vanishes, leaving two small cross terms.
            p = v1+g12*w*w2*v2**3
            z = v2+g21*w*w1*p**3
            k2 = w*w2*z**3
            k1 = w*w1*(v1+g12*k2)**3
            a += .5*(s1*k1+s2*k2)
            b -= .5*(c1*k1+c2*k2)
            if i+1 == steps//2:
                troughs.append(w*exp(-pi*q/4)*b*b)
                if j == J:
                    break
    assert len(peaks) == J and len(troughs) == J+1
    assert max(troughs)+n**(-1.5) < .04 and min(peaks) > .15**2
    return peaks


def read(b, c, bit):
    x = 2*log(MARK/b)
    length = floor(sqrt(900*pi*MARK/(MARK-b)))
    freq = length*pi/(2*log(b/c))
    possible = []
    center = round(2.5*freq)
    for n in range(max(1, center-1), center+2):
        off = abs(freq-.4*n)
        if off > .382:
            continue
        w = max(.25, off+.118)
        phase = (freq*x+(n % 2)*pi/2) % pi
        if min(phase, pi-phase)+2*w*w < 5*pi/16+.002:
            possible.append(n)
    if len(possible) != 1:
        return 0, 0, 9
    n = possible[0]
    J = n//2
    j = J+floor((1+n % 2)/2+.4*n*x/pi)
    if n % 2 or j == J+4:
        first = J+1
    elif j == J+1:
        first = J
    else:
        first = J+1-bit
    return n, j, j-first-2


def rows(n, peaks):
    for sign in (-1, 1):
        # Noise saturates at every peak, changing sign on each swing.
        # Every trough lies below .04. Evaluate the .10 gate separately.
        e = sign/n**1.5
        reports = [p+(e if j % 2 == 0 else -e)
                   for j, p in enumerate(peaks, 1)]
        assert all(a > b for a, b in zip(reports, reports[1:]))
        assert reports[-1] < .10 < reports[0]
        size = sum(value >= .10 for value in reports)
        first = 1+sum(value >= MARK for value in reports)
        J = n//2
        expected = J+1 if n % 2 else J+int(sign*(-1)**J > 0)
        assert first == expected
        h = reports[first-1]
        for err in (-1, 0, 1):
            j = first+2+err
            b = reports[j-1]
            bit = int(6*log(MARK/h) < log(MARK/b))
            gap = floor(sqrt(900*pi*MARK/(MARK-b)))
            if j+gap <= size:
                c = reports[j+gap-1]
                decoded = read(b, c, bit)
            else:
                c = 0.
                decoded = (0, 0, 9)
            shown = tuple(floor(z*10**7+.5) for z in (h, b, c))
            yield (n, sign, err, size, first, j, gap, bit, *shown, *decoded)


def verify(file, counts, details):
    with (ROOT/file).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER.split()
        observed = [tuple(map(int, row)) for row in reader]
    assert len(observed) == 12
    for index, n in enumerate(counts):
        a, b = integrate(n, 8), integrate(n, 16)
        difference = n**1.5*max(abs(x-y) for x, y in zip(a, b))
        assert difference < .01
        print(n, "maximum brightness change / sensor budget", difference)
        for coarse, fine, saved in zip(rows(n, a), rows(n, b),
                                       observed[6*index:6*index+6], strict=True):
            assert coarse == fine == saved, (coarse, fine, saved)
            if details:
                print(file, *saved)
            if file == "controls.csv":
                assert saved[5]+saved[6] > saved[3]
                assert saved[10:] == (0, 0, 0, 9)
            else:
                assert saved[5]+saved[6] <= saved[3]
                assert saved[-3:] == (n, saved[5], saved[2])
    print("533", file, "all rows checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    detailed = parser.parse_args().details
    verify("tests.csv", (121393, 121394), detailed)
    verify("controls.csv", (10000, 10001), detailed)
