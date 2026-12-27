"""Direct mode sums and independent local receiver jets without Laurent division."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(path, header):
    with (ROOT/path).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        return [tuple(map(int, row)) for row in rows]


def target(b, c, lam):
    modes = range(-b, b+1)
    v = {r: (r*(r+3)+2*c) % 7-3 if c else 0 for r in modes}
    p = {r: (r*(2*r-1)+3*c) % 5-2 if c != 1 else 0 for r in modes}
    sums = [defaultdict(int) for _ in range(4)]
    for j, k in product(modes, repeat=2):
        freq = j-k
        sums[0][freq] -= lam*lam*j*k*v[j]*v[k]
        sums[1][freq] += p[j]*p[k]
        sums[2][freq] += lam*(j*v[j]*p[k]-k*v[k]*p[j])
        if c == 0:
            sums[3][freq] -= lam*lam*j*k*p[j]*p[k]
    return tuple(sum(a*a for a in row.values()) for row in sums)


def mixed(u, v, t, j):
    # Ordinary time and space derivatives, evaluated at a single point.
    return sum(comb(t, k)*comb(j, i)*u[k][i]*v[t-k][j-i]
               for i in range(j+1) for k in range(t+1))


def local(b, lam, design, sign):
    # Evaluate the formal variable z^b at 2. Work with C/G(0) to remove
    # the radical, then multiply the squared normalized field by S(0).
    a = b*lam
    data = [(2, 1), (-2, 1)]
    data += [(0, 3)] if design else [(1, 6), (0, 11), (-1, 6)]
    s = [sum(c*Q(2)**j*(j*a)**d for j, c in data) for d in range(10)]
    g = [Q(1)]
    for j in range(1, 10):
        g.append((s[j]/s[0]-sum(comb(j, i)*g[i]*g[j-i] for i in range(1, j)))/2)
    c = [g, [Q(0)]*9]
    v = [2*a**j-Q((-a)**j, 16) for j in range(10)]
    w = [Q((-a)**j, 2)-Q(a**j, 4) for j in range(10)]
    x = [v, [sign*z for z in v[:9]]]
    y = [w, [-sign*z for z in w[:9]]]
    obs, f, bforce = [], [], []
    for t in range(10):
        obs.append([s[0]*mixed(c, c, t, j) for j in range(10-t)])
        if t >= 8:
            continue
        f.append([])
        bforce.append([])
        for j, u in enumerate(obs[t]):
            unit = int(t == j == 0)
            i = mixed(x, y, t, j)
            f[t].append(unit-2*u-16*i)
            bforce[t].append(unit-u-2*i)
        for field, rhs in ((c, bforce), (x, f), (y, f)):
            field.append([field[t][j+2]+mixed(rhs, field, t, j)
                          for j in range(8-t)])
    return [r[0] for r in obs], f[design*2][1], s[0]


def challenge(b, lam, design):
    up, derivative, value = local(b, lam, design, 1)
    down, other, s = local(b, lam, design, -1)
    first = 7+2*design
    assert up[:first] == down[:first]
    assert s == value and derivative == other
    j = Q(-63*b*lam, 64)
    assert up[first]-down[first] == -128*j*s*derivative != 0
    # In S times the difference the highest term comes from S² f'_r.
    # S leads at 2B. For r=0, f leads at B with coefficient -12.
    # For r=2, the quadratic part in S gives coefficient 3 at 4B.
    top = -128*j*b*lam*(12 if design else -12)
    return b, lam, design, first, (8 if design else 5)*b, top.numerator, top.denominator


def gain(details):
    # kappa times the perturbed J coefficient. Recover one edge inward.
    for b in range(1, 11):
        n = 2*b
        g = {n: Q(0)}
        for j in range(n-1, -1, -1):
            forcing = Q(j == n-1, 80)
            g[j] = (forcing+128*(n-j-1)*g[j+1])/(-16*(n+1-j))
        assert abs(g[0]) == Q(8**(n-1), 1280*n*(n+1))
        if details:
            print("B, constant coefficient gain", b, float(abs(g[0]))*96/(2*pi))


def verify(details):
    tests = read("tests.csv", "B c lambda design sites X Y J2 extra")
    controls = read("controls.csv", "B lambda design first mode num den")
    rows = []
    for b, c, lam in product(range(1, 4), range(4), range(1, 9)):
        out = target(b, c, lam)
        for design, constant in enumerate((5, 3)):
            rows.append((b, c, lam, design, 8*b+constant, *out))
    assert tests == rows
    inputs = product(range(1, 4), range(1, 11), (0, 1))
    assert controls == [challenge(*q) for q in inputs]
    gain(details)
    if details:
        print("sites", sorted(set(t[4] for t in tests)))
        print("orders and counts", [(r, sum(t[3] == r for t in controls)) for r in (7, 9)])
    print("612 verified", len(tests), len(controls))


if __name__ == "__main__":
    options = argparse.ArgumentParser()
    options.add_argument("--details", action="store_true")
    verify(options.parse_args().details)
