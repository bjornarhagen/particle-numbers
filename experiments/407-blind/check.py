"""Replay the blind-prefix comparisons using weighted paths and backward polynomials."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path


SIGNS = (-1, 1)
UNIT = 10**12


def saved(name, header, count):
    with Path(__file__).with_name(name+".csv").open(encoding="ascii", newline="") as f:
        fields, *rows = csv.reader(f)
    assert fields == header.split() and len(rows) == count
    return iter(rows)


@cache
def circle(i, j):
    if i % 2 or j % 2:
        return F(0)
    a, b = i//2, j//2
    return F(factorial(i)*factorial(j),
             4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))


def multiply(f, g):
    result = {}
    for (i, j), x in f.items():
        for (k, l), y in g.items():
            index = i+k, j+l
            result[index] = result.get(index, 0)+x*y
    return {index: v for index, v in result.items() if v}


def path(signs, settings):
    poly = {(0, 0): 1}
    for answer, (x, y) in zip(signs, settings, strict=True):
        assert x*x+y*y == 1
        poly = multiply(poly, {(0, 0): F(1, 2), (1, 0): F(answer*x, 2),
                               (0, 1): F(answer*y, 2)})
    return poly


def reverse(u):
    return -u[0], -u[1]


def short(h, tilted):
    total = right = F(0)
    for record in product(SIGNS, repeat=5):
        a, b, c, d, e = record
        lead = a*b
        settings = [(1, 0), (h, 0), (0, 1)]
        last = (F(5*a, 13), F(12*c, 13)) if tilted else (0, c)
        settings.append((a, 0) if h == lead else (0, -c))
        settings.append(last if h == lead else (0, -c))
        chance = sum(v*circle(*key) for key, v in path(record, settings).items())
        total += chance
        guess = lead if 1 in (d, e) else -lead
        if guess == h:
            right += chance
    assert total == 1
    return right


def payoff(h, tilted):
    e = (1, 0)
    a = b = c = e
    if tilted:
        a = F(12, 13), F(5, 13)
        b = F(4, 5), F(-3, 5)
        c = F(24, 25), F(7, 25)
    correct, total = {}, {}
    for result in product(SIGNS, repeat=3):
        lead, confirm, last = result
        ask = [a if h > 0 else reverse(a)]
        ask.extend([e, c] if lead == h else [reverse(b), reverse(b)])
        success = (lead if confirm > 0 or last > 0 else -lead) == h
        for key, value in path(result, ask).items():
            total[key] = total.get(key, 0)+value
            if success:
                correct[key] = correct.get(key, 0)+value
    assert {k: v for k, v in total.items() if v} == {(0, 0): 1}
    return correct


@cache
def power(x, y, n):
    if not n:
        return {(0, 0): 1}
    return multiply(power(x, y, n-1), {(1, 0): x, (0, 1): y})


@cache
def pullback(k, i, j):
    """Mean of X^i Y^j in the frame after k calibration answers."""
    if k == 1:
        return circle(i, j)+circle(i+1, j)
    if k == 2:
        u, v = F(20, 29), F(21, 29)
    else:
        slope = F(1, 2*k-2)
        u, v = (1-slope*slope)/(1+slope*slope), 2*slope/(1+slope*slope)
    assert u*u+v*v == 1
    value = F(0)
    for s in SIGNS:
        poly = multiply(power(u, s*v, i), power(-s*v, u, j))
        for (x, y), scale in poly.items():
            value += scale*(pullback(k-1, x, y)+s*pullback(k-1, x, y+1))/2
    assert abs(value) <= 1
    if j % 2:
        assert not value
    return value


def policies(tests, details):
    records = saved("policies", "n k x x2 x3 control tilted", 9)
    scores = {}
    for tilt in (False, True):
        minus, plus = [short(h, tilt) for h in SIGNS]
        assert plus == minus == (F(391, 416) if tilt else F(15, 16))
        scores[5, int(tilt)] = plus
    kernels = {(h, t): payoff(h, t) for h in SIGNS for t in (0, 1)}
    choices = []
    for n in range(6, 15):
        k = n-3
        x, y, z = [pullback(k, i, 0) for i in range(1, 4)]
        for t in (0, 1):
            results = [sum(weight*pullback(k, *key) for key, weight in kernels[h, t].items())
                       for h in SIGNS]
            assert results[0] == results[1] and F(1, 2) < results[0] < 1
            scores[n, t] = results[0]
        a, b = scores[n, 0], scores[n, 1]
        assert 4*a == 2+3*x-z
        choices.append(0 if a > b else 1 if a < b else -1)
        assert next(records) == list(map(str, (n, k, x, y, z, a, b)))
        if details:
            print("407", n, "simple", int(a*UNIT), "tilted", int(b*UNIT))
    tests["six"] = choices[0] == 1 and scores[6, 1]*100 > 95
    tests["switch"] = (-1 not in choices and choices[-1] == 0 and
                       sum(a != b for a, b in zip(choices, choices[1:])) == 1)
    return scores


def bracket(row):
    left = right = UNIT*2**(len(row)-1)
    for x, y in zip(row, row[1:]):
        target = x*y*UNIT*UNIT
        lo, hi = 0, target+1
        while lo+1 < hi:
            m = (lo+hi)//2
            if m*m <= target:
                lo = m
            else:
                hi = m
        left += lo
        right += lo if lo*lo == target else hi
    scale = 2**len(row)
    return left//scale, (right+scale-1)//scale


def error(p, blocks):
    l = (blocks-1)//2
    poly = [1]
    for _ in range(l):
        poly = [x-y for x, y in zip(poly+[0], [0]+poly)]
    value = sum(a*p**i/i for i, a in enumerate(poly, l+1))
    return value*factorial(blocks)/factorial(l)**2


def thresholds(scores, tests, details):
    data = saved("thresholds", "n low high policy blocks success floor", 40)
    p = 1-scores[5, 1]
    trial = 1-error(1-scores[5, 0], 3)
    assert 96*(1-trial) > 1 > 96*error(p, 3)
    assert error(p, 3) == F(748750, 71991296)
    for c in [3, 5]:
        l = c//2
        upper = F((2*l+3)*(2*l+2), (l+1)**2)*p*(1-p)
        assert error(p, c+2)/error(p, c) <= upper < F(1, 2)
    margins = {}
    pascal = [1]
    for n in range(2, 45):
        pascal = [x+y for x, y in zip([0]+pascal, pascal+[0])]
        if n < 5:
            continue
        low, high = bracket(pascal)
        if n <= 14:
            blocks = 0
            a, b = scores[n, 0], scores[n, 1]
            policy = int(a < b)
            success = scores[n, policy]
            if n > 5:
                tests["control", n] = (a*UNIT < low if n == 6 else a*UNIT > high)
            else:
                assert a*UNIT > high
        else:
            policy = 2
            blocks = max(i for i in range(1, n+1, 2) if i*5 <= n)
            success = 1-error(p, blocks)
            assert 1-success < F(1, 4*n)
            if n == 22:
                tests["simple", n] = trial > F(high, UNIT)
            elif n == 24:
                tests["simple", n] = trial < F(low, UNIT)
        floor = success.numerator*UNIT//success.denominator
        expected = (n, low, high, policy, blocks, success, floor)
        assert next(data) == list(map(str, expected))
        assert low <= high < floor
        margins[n] = floor-high
        if details:
            print("407", n, "margin in trillionths", margins[n])
    tests["margin"] = min(v for k, v in margins.items() if 15 <= k <= 24) < min(
        v for k, v in margins.items() if k < 15 or k > 24)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    tests = {}
    scores = policies(tests, options.details)
    thresholds(scores, tests, options.details)
    print("407 verified nine policy comparisons and 40 bounds")
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
