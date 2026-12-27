"""Recompute polynomial series and compare to the spatial derivative rule."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


def conv(a, b, n):
    return sum((a[i]*b[n-i] for i in range(n+1)), F(0))


def series(sign, slope, case, control):
    # Local stationary solutions in powers of x.
    q = F(-17*sign, 216) if not control and case == 6 else F(0)
    frequency = 0 if control and case == 4 else 2
    transverse = 0 if control and case == 3 else slope
    g = [F(1, 2), F(sign, 2)]
    x, y = [F(1, 2), q], [F(0), F(transverse)]
    for k in range(9):
        acc = [F(0)]*3
        for j in range(k+1):
            c = conv(g, g, j)
            v = conv(x, x, j)+conv(y, y, j)
            for i, z in enumerate((g, x, y)):
                well = c+2*v if i == 0 else 2*c+16*v
                if j == 0:
                    well -= 1 if i == 0 else 1+frequency**2
                acc[i] += z[k-j]*well
        for a, z in zip(acc, (g, x, y)):
            z.append(a/((k+1)*(k+2)))

    # Build sqrt(S) by squaring and division, then D by division.
    c = [F(0)]*11
    r = [F(0)]*10
    if control and case == 1:
        c = g
    elif not (control and case == 2):
        c[0] = F(1, 4) if not control and case == 4 else F(1)
        for j in range(1, 11):
            s = conv(g, g, j)+int(j == 1 and (control or case == 1))
            c[j] = (s-conv(c, c, j))/(2*c[0])
        if not control:
            for j in range(10):
                target = F(int((case >= 5 and j == 0) or (case == 2 and j == 1)), 2)
                r[j] = (target-conv(c, r, j))/c[0]
    return x, y, c, r, frequency


def evolve(x, y, c, r, w):
    # Arrays indexed by time power, then position power, then component.
    taylor = [list(zip(c, x, y)),
              [(u, -w*b, w*a) for u, a, b in zip(r, x, y)]]
    forces = []
    u = []
    for t in range(11):
        forces.append([])
        for n in range(11-t):
            sq = [F(0)]*3
            for j in range(t+1):
                for k in range(n+1):
                    a, b = taylor[j][k], taylor[t-j][n-k]
                    for i in range(3):
                        sq[i] += a[i]*b[i]
            if n == 0:
                u.append(sq[0]*factorial(t))
            z, total = sq[0], sq[1]+sq[2]
            unit = int(n+t == 0)
            f = unit-2*z-16*total
            forces[t].append((unit-z-2*total, f, f))
        if t >= 9:
            continue
        coeff = []
        for n in range(9-t):
            a = [v*(n+1)*(n+2) for v in taylor[t][n+2]]
            for j in range(t+1):
                for k in range(n+1):
                    for i in range(3):
                        a[i] += forces[j][k][i]*taylor[t-j][n-k][i]
            coeff.append([v/((t+1)*(t+2)) for v in a])
        taylor.append(coeff)
    return u, forces


def verify(name, control, details):
    with (HERE/name).open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == "twice_m b case first numerator denominator".split()
        rows = [tuple(map(int, row)) for row in data]
    labels = [(s, b, k) for s in (-1, 1) for b in (-1, 1)
              for k in range(1, 5 if control else 7)]
    assert [row[:3] for row in rows] == labels
    misses, rule_errors = [], []
    for row in rows:
        s, b, k, order, num, den = row
        x, y, c, r, w = series(s, b, k, control)
        plus, force = evolve(x, y, c, r, w)
        minus, _ = evolve(x, y, c, r, -w)
        diff = [a-z for a, z in zip(plus, minus)]
        observed = next((j for j in range(11) if diff[j]), 0)
        val = diff[observed]
        assert row[3:] == (observed, val.numerator, val.denominator)
        target = 0 if control else (7, 8, 9, 9, 9, 10)[k-1]
        if order != target:
            misses.append(row)
        if not control:
            slopes = [force[j][1][1]*factorial(j) for j in range(4)]
            slopes[0] += s  # −f_old′ = 2G²′ + 16 I′
            slopes[0] += 16*x[1]
            n = target-7
            if any(slopes[:n]) or diff[target] != -128*c[0]**2*b*slopes[n]:
                rule_errors.append(row)
    if details:
        print(name, Counter(row[3] for row in rows))
        print("case 6", [row for row in rows if row[2] == 6])
        print("prediction misses", misses, "rule errors", rule_errors)
    return len(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    print("621 verified", verify("tests.csv", False, details),
          verify("controls.csv", True, details))
