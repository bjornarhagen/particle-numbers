"""Recompute slab and cap volumes by parts and integrate the return times."""

import argparse
import csv
import math
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(name, header):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        return [tuple(map(int, row)) for row in reader]


def section(radius, lo, hi, power):
    """Integrate (radius²-x²)^power in the original displacement units."""
    square = radius**2
    value = hi-lo
    for j in range(1, power+1):
        edge = hi*(square-hi**2)**j-lo*(square-lo**2)**j
        value = (edge+2*j*square*value)/(2*j+1)
    return value


def verify_bounds(details):
    data = rows("tests.csv", "n p q clipped bound")
    keys = list(product([4, 5, 8, 10], [2, 4, 6], [2, 4, 8, 16]))
    assert [item[:3] for item in data] == keys
    for n, p, q, clipped, bound in data:
        scale = 10**p
        r = Q(1, scale*2**q)
        R = r+Q(283, 200*scale)
        h = Q(1, 16*scale**2)
        cut = min(r, h)
        assert clipped == int(cut != r)
        # Exclude the common factor of the unit cross-sectional volume.
        small = section(r, -cut, cut, n)/r
        large = R*section(R, h, R, n-1)
        loss = ((Q(1, 4)+R)/(Q(1, 4)-R))**math.ceil(n/2)
        assert 0 < (bound-1)*small < large*loss <= bound*small
    if details:
        print("Clipped", sum(row[3] for row in data),
              "bounds", min(row[-1] for row in data), max(row[-1] for row in data))


def time_to_return(q, s, rate):
    # The outward-to-inner travel integral, using tan(theta)=sinh(x).
    # Doubling it returns the same intensity for either sign.
    delta = math.ldexp(float(s), -q)
    start_sq = 1+delta
    scale = start_sq+max(delta, 0.)

    def integrand(j):
        return 1/math.sqrt(scale+abs(delta)*math.sinh(j/rate)**2)

    end = 64*rate
    inner = math.fsum((4 if j%2 else 2)*integrand(j) for j in range(1, end))
    return 2*math.sqrt(2)*(integrand(0)+inner+integrand(end))/(3*rate)


def verify_controls(details):
    data = rows("controls.csv", "q s period ratio")
    keys = list(product([4, 8, 12, 16, 24, 32, 40, 52], [-1, 1]))
    assert [item[:2] for item in data] == keys
    refinement = gap = 0.
    for q, s, period, ratio in data:
        low, high = (time_to_return(q, s, rate) for rate in (32, 64))
        factor = math.sqrt(2)*(q+4)*math.log(2)
        refinement = max(refinement, abs(high-low), abs(high-low)/factor)
        gap = max(gap, abs(high-period/1e10), abs(high/factor-ratio/1e10))
        if details:
            print(q, s, high, high/factor)
    if details:
        print("Refinement", refinement, "cross", gap)
    assert max(refinement, gap) < 1e-8


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    verify_bounds(options.details)
    verify_controls(options.details)
    print("620 verified 48 volume bounds and 16 returns near the separatrix")
