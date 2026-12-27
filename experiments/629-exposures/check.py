"""Check the comparison with raw-unit endpoint bounds."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
HALF = Q(1, 2)
SPREAD = (Q(15, 32), HALF)
E, L = Q(5, 8), Q(3, 2)


def read(name, columns):
    with (HERE/name).open(newline="") as f:
        inp = csv.reader(f)
        assert next(inp) == columns.split()
        return [tuple(map(int, line)) for line in inp]


def diagonal(time, nu):
    return time*nu/2+Q(1, 16)


def diag_minimax():
    # Center the extreme remaining diagonal terms after subtraction.
    k = sum(diagonal(L, x) for x in SPREAD)/sum(diagonal(E, x) for x in SPREAD)
    errors = [diagonal(L, x)-k*diagonal(E, x) for x in SPREAD]
    assert errors[0] < 0 and errors[1] == -errors[0]
    return k


def windows(n, r):
    ell, rho = Q(96, n), Q(r, 1024)
    radius = Q(17, 64)+Q(1, 16)+Q(1, 32)
    assert radius <= E-rho and E+rho+radius <= 1
    assert 1+radius <= L-rho and L+rho+radius <= 2
    assert (L+rho)*ell <= Q(15, 100) and Q(1, n) <= Q(1, 1000)

    def remainder(time):
        return Q(18, 25)*(time*ell)**4/n**2

    return rho, (ell/n)**2, remainder


def check(row, k):
    n, r, p, z, saved = row
    rho, scale, cost = windows(n, r)
    gain = Q(p, 2000)
    early = E+rho
    late = L+rho
    span = (L-early*k)/2
    # Shape, timing and cross terms at unit cell height.
    shape = max(abs(diagonal(L, v)-k*diagonal(E, v)) for v in SPREAD)
    time = max(abs((j-i*k)*rho/4) for i, j in product((-1, 1), repeat=2))
    assert span > 0
    left = scale*(Q(1, 32)-3*(shape+time+Q(2*z, 8000)))
    reference = Q(1, 128)
    initial = 2*scale*reference**2+cost(reference)
    # Keep one entry for each raw contrast.
    for weight, t, count in [(1, late, 3)]+[(k, early, 1)]*3:
        upper = scale*(t*count/4+Q(count**2, 16))+cost(t)
        drift = max(abs(g*upper) for g in (-gain, gain))
        bias = max(abs((1+g)*initial) for g in (-gain, gain))
        left -= weight*(cost(t)+drift+bias+2*scale/2000)
    assert saved <= left*10**12/scale < saved+1


def single(row):
    n, r, hi, lo = row
    rho, scale, cost = windows(n, r)
    gaps = []
    for v, t in product(SPREAD, (L-rho, L+rho)):
        common = 3*t*v/2
        err = cost(L+rho)
        # Three ideal arrows have sums of squared length five or one.
        even = scale*(common+Q(5, 16))
        mixed = scale*(common+Q(1, 16))
        gaps.append(((even-err)-(mixed+err), (mixed-err)-(even+err)/4))
    for values, bound in zip(zip(*gaps), (hi, lo)):
        assert bound <= min(values)*10**12/scale < bound+1


def verify(details):
    tests = read("tests.csv", "n r p z margin12")
    controls = read("controls.csv", "n r higher12 lower12")
    lengths = (1024, 1536, 2048, 3072, 4096, 8192)
    settings = list(product(lengths, (0, 1, 2, 4)))
    assert [row[:2] for row in controls] == settings
    assert [row[:4] for row in tests] == [
        (n, r, p, z) for n, r in settings for p in (0, 1, 4) for z in (0, 1, 5)]
    k = diag_minimax()
    for row in tests:
        check(row, k)
    for row in controls:
        single(row)
    if details:
        print("minimax factor", k)
        print("primary", [row for row in tests if row[1:4] == (2, 1, 1)])
        print("inconclusive counts", [(n, sum(r[0] == n and r[-1] <= 0 for r in tests))
                                      for n in lengths])
        print("minimum ordered margins", min(r[-2] for r in controls),
              min(r[-1] for r in controls))
    print("629 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
