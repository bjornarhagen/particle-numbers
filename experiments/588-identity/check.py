"""Independently check the cone constants, noise thresholds and lattice series."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(file, header, count):
    with (HERE/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == count and all(len(r) == len(header.split()) for r in rows)
    return rows


def constants():
    # Independent rational bounds on the integral operator and force terms.
    area, overlap = Q(1, 32), Q(1, 4*64**2)
    c, v = Q(9, 8), Q(1, 8)
    assert 2*c*c+16*v*v-1 < 2
    assert area*((c*c-1)+2*v*v)*c < Q(1, 8)
    assert area*(1+2*v) < v
    assert 1/(1-2*area) == Q(16, 15)
    assert 3*c*c+2*v*v-1 < 4
    assert 2*c/(1-4*overlap) < 4
    assert 16+4*c*4*overlap < 17
    assert Q(16, 15)*17/(1-2*overlap) < 20
    assert 2*Q(16, 15)*20*area**2 < 1
    assert 2*Q(16, 15)**2/(1-overlap) < 3
    assert 2*Q(14, 15)**2-3*overlap > Q(17, 10)
    assert 2*Q(16, 15)**2+3*overlap < Q(23, 10)
    assert 2*Q(7, 8)*Q(17, 10)-48*overlap > Q(29, 10)
    assert 2*c*Q(23, 10)+48*overlap < Q(53, 10)
    assert 2*Q(7, 8)*Q(29, 10)/4 > Q(12, 10)
    assert 2*c*Q(53, 10)/4 < Q(32, 10)
    # log(2) = 2 atanh(1/3), with the denominators on the tail >=3.
    assert Q(2, 3)+Q(2, 3)*Q(1, 27)/(1-Q(1, 9)) < Q(7, 10)


def check_budget(low, high, fail, passed):
    assert 1 <= fail < passed
    assert (1 << fail)*high <= 2 < (2 << fail)*high
    assert (1 << (passed-1))*low <= 2 < (1 << passed)*low


def noise(rows, details):
    keys = product(range(1, 6), (1, 2), (0, 2, 4, 8, 16, 32), (1, 5, 10))
    for row, (i, halve, p, dc) in zip(rows, keys, strict=True):
        d, k, mode, angle, vf, vp, cf, cp = row
        assert (d, mode, angle) == (2**i-1, p, dc)
        n = (d+1)*64*halve
        assert n == (1 << k)
        if p == 0:
            F = Q(1, n**4*2**n)
            a, b = [F*(4*n+s*n*n) for s in (Q(2, 3), Q(7, 10))]
        else:
            F = Q(1, (p+1)*(p+2)*n**(p+2))
            a = b = (p+2)*F*n
        check_budget(Q(17*dc, 200)*a*a, Q(23*dc, 200)*b*b, vf, vp)
        check_budget(Q(12*dc, 200)*F*F, Q(32*dc, 200)*F*F, cf, cp)
        assert cf >= vp
    if details:
        print("thresholds for opposite signs at the largest tested delay per d")
        for row in rows:
            if row[3] == 10 and 2**row[1] == 64*(row[0]+1):
                print(*row)


def series(m, right):
    # Ordinary Taylor coefficients in z=t² of C-1 and the two parts
    # of v/t on a nonperiodic line. Exclude the outermost site on
    # either side at each step so we never need boundary data.
    top = 2*m+2
    state = {}
    for i in range(-top, top+1):
        x, y = (5, 0) if i == -m else right if i == m else (0, 0)
        state[i] = [[Q(0)], [Q(x)], [Q(y)], [], []]
    for n in range(top+1):
        def mul(a, b, k):
            return sum((a[j]*b[k-j] for j in range(k+1) if a[j] and b[k-j]), Q(0))

        radius = top-n
        for i in range(-radius, radius+1):
            h, x, y, r, w = state[i]
            r.append(2*h[n]+mul(h, h, n))
            w.append(mul(x, x, n-1)+mul(y, y, n-1))
        for i in range(1-radius, radius):
            h, x, y, r, w = state[i]
            for j, a in enumerate((h, x, y)):
                lap = state[i-1][j][n]-2*a[n]+state[i+1][j][n]
                if j == 0:
                    force = -r[n]-2*w[n]-mul(r, h, n)-2*mul(w, h, n)
                    den = (2*n+2)*(2*n+1)
                else:
                    force = -a[n]-2*mul(r, a, n)-16*mul(w, a, n)
                    den = (2*n+3)*(2*n+2)
                a.append((lap+force)/den)
    return state[0][4], state[0][3]


def discrete(rows, details):
    pairs = [(-3, 4), (0, 5), (3, 4), (5, 0)]
    for m in range(1, 9):
        x0, y0 = series(m, (-5, 0))
        for row, (u, w) in zip(rows[4*m-4:4*m], pairs, strict=True):
            n = 4*m+2
            gap = 10*(u+5)*comb(n, n//2)
            assert row == (m, u, n, gap, n+2, 4*gap)
            x, y = series(m, (u, w))
            assert x[:n//2] == x0[:n//2] and y[:-1] == y0[:-1]
            assert (x[n//2]-x0[n//2])*factorial(n) == gap
            assert (y0[-1]-y[-1])*factorial(n+2) == gap*4
        if details:
            print("distance", m, "first distinguishing orders", n, n+2)


def verify(details):
    constants()
    noise(table("tests.csv", "d k p dc v_fail v_pass c_fail c_pass", 180), details)
    discrete(table("controls.csv", "m u v_order v_gap c_order c_gap", 32), details)
    print("588 verified 180 precision budgets and 32 pairs of lattice Taylor series")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
