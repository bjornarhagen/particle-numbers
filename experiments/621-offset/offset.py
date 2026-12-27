"""Ordinary derivatives of the receiver and two carrier components."""

import csv
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 10


def mul(a, b, k):
    return sum(comb(k, j)*a[j]*b[k-j] for j in range(k+1))


def stationary(m, q, b, omega):
    g, x, y = [F(1, 2), m], [F(1, 2), q], [F(0), b]
    c, f = [], []
    for k in range(N-1):
        s = mul(g, g, k)
        i = mul(x, x, k)+mul(y, y, k)
        c.append(s+2*i-int(k == 0))
        f.append(2*s+16*i-(1+omega**2)*int(k == 0))
        g.append(mul(c, g, k))
        x.append(mul(f, x, k))
        y.append(mul(f, y, k))
    return g, x, y


def receiver(g, height, alpha, d, beta):
    # Determine B from B², then D from 2BD, one derivative at a time.
    pos = [height]
    for k in range(1, N+1):
        pos.append(F(0))
        target = mul(g, g, k)+alpha*int(k == 1)
        pos[k] = (target-mul(pos, pos, k))/(2*height)
    vel = []
    for k in range(N):
        vel.append(F(0))
        target = d*int(k == 0)+beta*int(k == 1)
        vel[k] = (target-2*mul(pos, vel, k))/(2*height)
    return pos, vel


def jet(a, b, t, k):
    return sum(comb(t, j)*mul(a[j], b[t-j], k) for j in range(t+1))


def movie(pos, vel, x, y, w):
    fields = [[pos, vel], [x, [-w*z for z in y[:-1]]],
              [y, [w*z for z in x[:-1]]]]
    c, f = [], []
    values = []
    for t in range(N-1):
        c.append([])
        f.append([])
        for k in range(N-t-1):
            u, v, w2 = (jet(a, a, t, k) for a in fields)
            unit = int(t == k == 0)
            c[t].append(unit-u-2*(v+w2))
            f[t].append(unit-2*u-16*(v+w2))
            if k == 0:
                values.append(u)
        for field, coefficient in zip(fields, (c, f, f)):
            field.append([field[t][k+2]+jet(coefficient, field, t, k)
                          for k in range(N-t-1)])
    for t in (N-1, N):
        values.append(jet(fields[0], fields[0], t, 0))
    return values


def trial(m, b, case, control):
    omega = 2
    if control:
        if case == 3:
            b = 0
        if case == 4:
            omega = 0
    setting = 1 if control else case
    q = -17*m/108 if setting == 6 else F(0)
    g, x, y = stationary(m, q, b, omega)
    if control and case in (1, 2):
        pos = g if case == 1 else [F(0)]*(N+1)
        vel = [F(0)]*N
    else:
        height = F(1, 4) if setting == 4 else F(1)
        pos, vel = receiver(g, height, int(setting == 1),
                            int(setting >= 5), int(setting == 2))
    plus = movie(pos, vel, x, y, omega)
    minus = movie(pos, vel, x, y, -omega)
    for k, (a, z) in enumerate(zip(plus, minus, strict=True)):
        if a != z:
            return k, (a-z).numerator, (a-z).denominator
    return 0, 0, 1


def save(file, control):
    rows = []
    for sign, b, case in product((-1, 1), (-1, 1), range(1, 5 if control else 7)):
        rows.append((sign, b, case, *trial(F(sign, 2), b, case, control)))
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow("twice_m b case first numerator denominator".split())
        out.writerows(rows)
    print(file, len(rows), rows[:6])


if __name__ == "__main__":
    save("tests.csv", False)
    save("controls.csv", True)
