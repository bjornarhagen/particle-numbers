"""305. Count angular noise subintervals directly and check cutoff inequalities."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def table(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        yield from rows


def phases():
    rows = table("phases.csv", "law distinct_directions first_within count_within")
    assert next(rows) == ["quadratic", "2", "2", "255"]
    for r, period, first in [(Q(1, 2), 4, 2), (Q(1), 2, 16), (Q(2), 1, 128)]:
        # Inverting (sqrt(n²+R²)-n) R/2 <= 1/64 gives this cutoff.
        cutoff = 16*r**3-Q(1, 64)/r
        assert first-1 < cutoff <= first
        assert (r/2).denominator == period and 2*Q(1, 64) < Q(1, 2*period)
        assert next(rows) == list(map(str, (r, period, first, 257-first)))
    assert next(rows, None) is None


def experiment(n, width):
    # Multiply a full turn by 480. All decision boundaries have even
    # coordinates. The odd coordinates give equal-mass cell interiors.
    half = 480*width
    assert half.denominator == 1 and not half % 2
    errors = range(1-int(half), int(half), 2)

    def dist(z):
        return min(z % 480, -z % 480)

    y = [(z-120*n*n) % 480 for z in errors]
    first = Q(sum(dist(v+120) < dist(v) for v in y), len(y))
    a = Q(sum(dist(z-160*n*n) > 80 for z in errors), len(y))
    b = Q(sum(dist(z-96*n*n) > 48 for z in errors), len(y))
    return first, a, b, (first*a+first*b)/2


def decisions(details):
    rows = table("decisions.csv", "error n continue yes_at_third yes_at_fifth yes")
    for width in (Q(1, 16), Q(1, 8), Q(3, 16)):
        cases = {}
        for n in range(2, 32):
            row = tuple(map(Q, next(rows)))
            assert row[:2] == (width, n)
            cases[n % 30] = row[2:]
        yes = {}
        for n in range(2, 122):
            values = experiment(n, width)
            # The 30 spatial weights recover this one residue exactly
            # because all other complete geometric sums vanish.
            assert values == cases[n % 30]
            yes[n] = values[-1]
        assert yes[19] == yes[49]
        if width == Q(1, 16):
            primes = {n for n in yes if all(n % k for k in range(2, isqrt(n)+1))}
            assert all(yes[p] == 1 for p in primes if p > 5)
            assert sum(yes[n] == 1 for n in yes.keys()-primes) >= 5
        else:
            assert yes[19] < 1
        if details:
            print("error", width, "P(yes) at 19 and 49", yes[19],
                  "counts always accepted", sum(y == 1 for y in yes.values()))
    assert next(rows, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    phases()
    decisions(parser.parse_args().details)
    print("305 checked four frequency laws and 360 decisions")
