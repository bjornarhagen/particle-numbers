"""Replay pulse costs and bound continuous inputs from the gain corners."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**15


def read(file, fields):
    with (HERE/file).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == fields.split()
        return [tuple(map(int, row)) for row in table]


def cosine_integral(exponent):
    result = Q(2)
    for power in range(2, exponent+1, 2):
        result *= Q(power-1, power)
    return result


def costs(m):
    area = cosine_integral(8)/m
    norm2 = cosine_integral(16)/m
    t = Q(32, m)
    c = Q("1.001")
    assert 1+16*Q(".23")**2+Q("1.05")*(c*c-1) < 2
    assert c+c*c < Q("2.004")
    # Carrier wave integral, in multiples of its launch amplitude.
    err = t*area/(1-t*t)
    assert (1+err)*Q(".225") < Q(".23")
    weighted = norm2+2*err*area+err*err*t
    # Absolute error per unit total signed-source weight.
    alpha = Q("2.004")*t*t/2
    peak = c*area*weighted/(2*(1-alpha))
    assert Q("1.05")*(Q(".2")**2+Q(".225")**2) < Q(".1")
    assert peak/10 < Q(".001")
    unit = area*norm2
    assert peak**2/10 < unit/10**5
    error = 2*alpha*peak + area*(c*weighted-norm2) + unit/10**5
    return unit, error


def interval(m, a, sign, first, second):
    q, cost = costs(m)
    b = a+Q(sign, 40)
    terms = [-first*a*a, second*b*b]
    limits = [sum(u*(q+k*cost) for u, k in zip(terms, pair))
              for pair in product((-1, 1), repeat=2)]
    return min(limits), max(limits)


def tests(rows):
    expected = product(range(80, 257), (0, 1, 5), (-1, 1))
    for row, key in zip(rows, expected, strict=True):
        m, p, sign, rho, raw, passed = row
        assert row[:3] == key
        unit, cost = costs(m)
        assert rho-1 < cost*10**12/unit <= rho
        # The uniform error cost uses both upper gains. Check it separately
        # from the tighter direct gain-corner calculation.
        extremes = [1-Q(p, 100), 1+Q(p, 100)]
        lo = None
        for a, u, v in product((Q(".1"), Q(".2")), extremes, extremes):
            b = a+Q(sign, 40)
            peak = max(extremes)*(a*a+b*b)
            lower = sign*unit*(v*b*b-u*a*a)-peak*cost
            assert all(sign*x >= lower for x in interval(m, a, sign, u, v))
            lo = lower if lo is None else min(lower, lo)
        assert raw <= lo*UNIT < raw+1
        assert passed == int(raw > 30000000)


def controls(rows):
    expected = product(range(6), (2, 3, 4), range(-1, 2))
    for row, key in zip(rows, expected, strict=True):
        mode, a20, sign, low, high = row
        assert row[:3] == key
        first = int(mode not in (1, 5))
        second = [1, 1, 0, -1, Q(1, 4), 0][mode]
        a, b = interval(128, Q(a20, 20), sign, first, second)
        assert low <= UNIT*a < low+1 and high-1 < UNIT*b <= high


def verify(details):
    main = read("tests.csv", "m p sign radius12 minimum15 pass")
    extra = read("controls.csv", "mode A20 sign lo15 hi15")
    tests(main)
    controls(extra)
    if details:
        print("primary", [r for r in main if r[:2] == (128, 1)])
        for pct in (0, 1, 5):
            limits = {m: min(row[-2] for row in main if row[:2] == (m, pct))
                      for m in range(80, 257)}
            good = [m for m, x in limits.items() if x > 30000000]
            best = max(limits, key=limits.get)
            print("percentage, count, ends, best", pct, len(good), good[:1], good[-1:],
                  best, limits[best])
        print("upper endpoints weakened", max(r[-1] for r in extra if r[0] == 4))
    print("631 verified", len(main), len(extra))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
