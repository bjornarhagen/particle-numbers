"""Enclose the marker velocity at a specified turning point of the full clock."""

import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**48
FIELD = 10000*S
P = 28
TICK = 10**9
WIDTH = TICK//4
STEPS = 5731


def derivative(poly):
    return [j*x for j, x in enumerate(poly) if j]


def segment(state, p, q):
    # k=p/q. Scaled site displacements in z=4t-i, rounded to multiples of 1/S.
    x, w = [*state[:2]]+[0]*(P-1), [*state[2:]]+[0]*(P-1)
    r, s = [0]*(2*P+1), [0]*(2*P+1)
    defect = 0
    for j in range(3*P+1):
        if j <= 2*P:
            u = -2*FIELD*x[j] if j <= P else 0
            v = -2*FIELD*w[j] if j <= P else 0
            for i in range(max(0, j-P), min(P, j)+1):
                u -= x[i]*x[j-i]
                v -= w[i]*w[j-i]
            r[j] = (q-p)*u-p*v
            s[j] = q*v-2*p*u
            a, b = FIELD*r[j], FIELD*s[j]
        else:
            a = b = 0
        for i in range(max(0, j-2*P), min(P, j)+1):
            a += x[i]*r[j-i]
            b += w[i]*s[j-i]
        if j+2 <= P:
            scale = 16*q*FIELD**2*(j+1)*(j+2)
            x[j+2] = (a+scale//2)//scale
            w[j+2] = (b+scale//2)//scale
            a -= x[j+2]*scale
            b -= w[j+2]*scale
        defect += 2*abs(a)+abs(b)
    nxt = sum(x), sum(derivative(x)), sum(w), sum(derivative(w))
    return nxt, x, w, defect


def value(poly, ns):
    v, power = poly[-1], 1
    for c in reversed(poly[:-1]):
        power *= WIDTH
        v = ns*v+c*power
    return v, power


def window(peak, x, w, index):
    a, b = 0, WIDTH
    while b-a > 1:
        mid = (a+b)//2
        if value(peak, mid)[0] > 0:
            a = mid
        else:
            b = mid
    assert a > 0 and b < WIDTH
    for sign, tick in ((1, a-1), (-1, b+1)):
        speed, den = value(peak, tick)
        assert sign*4*speed*10**10 > 3*S*den
    marker = derivative([u-v for u, v in zip(x, w)])
    speed, den = value(marker, a)
    floor = (4*speed*10**8)//(3*S*den)
    return index*WIDTH+a-1, index*WIDTH+b+1, floor-4, floor+5


def certify(code, k):
    p, q = k.numerator, k.denominator
    den = q*FIELD**2*S
    state = 2*S, 0, -S, 0
    maxima = minima = 0
    blocks, final = [], None
    for first in range(0, STEPS, 128):
        defect = size = signed = curved = peaks = troughs = 0
        for index in range(first, min(first+128, STEPS)):
            state, x, w, err = segment(state, p, q)
            defect = max(defect, err)
            size = max(size, sum(map(abs, x)), sum(map(abs, w)))
            v = derivative([2*u+z for u, z in zip(x, w)])
            start, end = v[0], sum(v)
            assert 4*abs(end)*10**10 > 3*S
            assert (start == 0 if index == 0 else 4*abs(start)*10**10 > 3*S)
            if 80*(abs(start)-sum(map(abs, v[1:]))) > 3*S:
                signed += 1
                continue
            curve = derivative(v)
            assert 64*(abs(curve[0])-sum(map(abs, curve[1:]))) > 3*S
            curved += 1
            if start >= 0 > end:
                if maxima == 228:
                    final = window(v, x, w, index)
                maxima += 1
                peaks += 1
            elif start < 0 < end:
                minima += 1
                troughs += 1
        assert defect*10**19 < den and size <= 4*S
        blocks.append((code, first//128, -(-defect*10**30//den), -(-size//S),
                       signed, curved, peaks, troughs))
    assert maxima == 229 and minima == 228 and 40*end < -3*S
    print("Coupling", code, k, "window", final, "max defect30",
          max(row[2] for row in blocks), flush=True)
    return blocks, (code, p, q, *final)


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    star = Q(721**2-456**2, 2*721**2+456**2)
    tests, controls = [], []
    for j, k in enumerate((star-Q(4, 10**9), star-Q(2, 10**9), Q(".2500004"), star)):
        rows, control = certify(j, k)
        tests.extend(rows)
        controls.append(control)
    save("tests.csv", "id block defect size signed curved maxima minima", tests)
    save("controls.csv", "id numerator denominator left right low high", controls)
