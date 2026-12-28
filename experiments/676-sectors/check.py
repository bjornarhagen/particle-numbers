"""Independent angle tests, causal history counts and interval refinement."""

import argparse
import csv
from cmath import exp
from itertools import product
from math import gcd, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(file, header):
    with (ROOT/file).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        for row in data:
            yield tuple(map(int, row))


def trial(n, sector, move):
    # Propagate the shift of the curve without retaining individual modal phases.
    dx = .39*move
    center = n
    for k, delta in enumerate([0, 2, -1, 0, -3, 1, 1, 2, -1, 0, -3, 1, 1]):
        center += delta
        if k:
            dx -= center*pi/2
        s = pi*((2*(sector+k)-1) % 8)/8
        # Test containment after rescaling the semiaxes to a unit circle.
        r = exp(1j*s)
        inside = int(abs(complex(r.real/2, r.imag))*sqrt(8/5) < 1)
        # Compute the first two coefficients from pairwise cross terms.
        left, mid, right = .5/r*exp(-1j*dx), sqrt(8/5), 1.5/r*exp(1j*dx)
        assert abs(abs(left)**2+mid**2+abs(right)**2-4.1) < 1e-12
        a, b = mid*(right+left.conjugate()), right*left.conjugate()
        sign = (a*a/b).imag
        sector_now = (sector+k) % 4
        assert (sign > 0) == (sector_now in (0, 3))
        observed = center+inside
        predicted = center+int(sector_now < 2)
        assert observed == predicted
        yield (n, sector, move, k, delta, center, observed, predicted, int(sign > 0))


def histories():
    # Subtract known carrier increments. Put the current reading at zero.
    for unknown, required in ((False, 1), (True, 2)):
        for depth in range(required+1):
            groups = {}
            for j in range(4):
                carrier = -int(j < 2) if unknown else 0
                def read(t):
                    return carrier+int((j+t) % 4 < 2)
                history = tuple(read(-t) for t in range(depth+1))
                groups.setdefault(history, set()).add(tuple(read(t) for t in range(1, 5)))
            assert (max(map(len, groups.values())) == 1) == (depth == required)
            if depth == 0:
                assert max(map(len, groups.values())) == (4 if unknown else 2)


def partition(a, b):
    # Track feasible segments of the initial semicircle for each successive word.
    # For sqrt(2)-1 use the opposite rational endpoint from the driver.
    if b == 0:
        a, b = 665857-470832, 470832
        assert (a+b)**2-2*b*b == 1
        assert 2*b > 128
    unit = 4*b
    pieces = [(-b, b, 0)]
    for k in range(64):
        refined = []
        for left, right, prefix in pieces:
            offset = 4*k*a+b
            cell = (left+offset)//(2*b)
            mid = min(right, (cell+1)*(2*b)-offset)
            refined.append((left, mid, 2*prefix+1-cell % 2))
            if mid < right:
                refined.append((mid, right, 2*prefix+cell % 2))
        pieces = refined
        assert all(l < r for l, r, _ in pieces)
        assert sum(r-l for l, r, _ in pieces) == unit//2
        assert len({z for _, _, z in pieces}) == len(pieces)
        yield len(pieces)


def check(details):
    obs = rows("tests.csv", "n sector shift step input carrier observed predicted extra")
    for key in product((-2, 0, 2), range(4), range(3)):
        for row in trial(*key):
            assert next(obs) == row
    assert next(obs, None) is None
    histories()
    controls = rows("controls.csv", "numerator denominator length words per_label")
    for a, b in [(0, 1), (1, 2), (1, 4), (1, 3), (2, 5), (3, 8),
                 (5, 12), (1, 7), (8, 21), (13, 34), (0, 0)]:
        for length, count in enumerate(partition(a, b), 1):
            if length <= 24 or length in (32, 64):
                assert count == (min(length, b//gcd(b, 2*a)) if b else length)
                assert next(controls) == (a, b, length, 2*count, count)
        if details:
            print("Ratio", (a, b), "length 64, per label", count)
    assert next(controls, None) is None

    # For the altered clock and center count crossings directly.
    def winding(q, center):
        rot = exp(-1j*pi*q)
        h = [center+rot*(1.5*z+.5/z) for z in
             (exp(2j*pi*(i+.33)/2048) for i in range(2048))]
        assert min(map(abs, h)) > 2*2*pi/2048
        return sum((int(b.imag > 0)-int(a.imag > 0))
                   for a, b in zip(h, h[1:]+h[:1]) if a.real*b.imag-b.real*a.imag
                   and (a.real*b.imag-b.real*a.imag)*(b.imag-a.imag) > 0)

    errors = [j for j in range(25)
              if winding(j/4-.125, sqrt(1.6)) != winding(j/4-.125+j/130, sqrt(1.6))]
    assert errors[0] == 17
    assert [[winding(y+t/4, sqrt(4/3)) for t in (-1, 0, 1)]
            for y in (0, .125)] == [[1, 1, 1], [1, 1, 0]]
    print("676 verified 468 readings, 286 partitions, histories and detuning")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
