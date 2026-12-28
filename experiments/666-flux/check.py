"""Verify each entry using the full chain on memory and hidden law."""

import argparse
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
RATES = ((0, 1), (1, 50), (3, 100), (1, 10), (3, 25), (1, 8),
         (7, 50), (3, 20), (4, 25), (1, 6))
COINS = (0, 1, 2, 3, 4, 5, 6, 8, 12)


def masses():
    even = [0, 0]
    hits = [[0, 0], [0, 0]]
    for law, weights in enumerate(LAWS):
        for label, noise in product((-1, 0, 1), range(-2, 3)):
            d = label-noise
            w = weights[noise+2]
            even[law] += (d % 2 == 0)*w
            low = (d > 0)-(d < 0)
            high = low if abs(d) > 1 else int(d == 0)
            for t, guess in enumerate((low, high)):
                hits[t][law] += (label == guess)*w
    return even, hits


EVEN, HITS = masses()


def kernel(k, rate, s):
    change, den = rate
    size = 1 << s
    scale = 120*den*size
    rows = []
    for state, law in product(range(k), (0, 1)):
        row = [0]*(2*k)
        for after in (0, 1):
            weight = change if after != law else den-change
            row[after] += weight*(120-EVEN[law])*size
            row[2*state+after] += weight*EVEN[law]*(size-1)
            row[2*min(state+1, k-1)+after] += weight*EVEN[law]
        assert sum(row) == scale
        rows.append(row)
    return rows, scale


def solve(matrix, target):
    n = len(target)
    system = [[*map(Fraction, row), Fraction(rhs)]
              for row, rhs in zip(matrix, target, strict=True)]
    for i in range(n):
        j = next(j for j in range(i, n) if system[j][i])
        system[i], system[j] = system[j], system[i]
        pivot = system[i][i]
        system[i] = [x/pivot for x in system[i]]
        for j in range(n):
            if i != j and (coeff := system[j][i]):
                system[j] = [a-coeff*b for a, b in zip(system[j], system[i], strict=True)]
    return [row[-1] for row in system]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def distribution(rows, scale):
    # Impose the initial equal mixture even when there is no switching.
    n = len(rows)
    matrix = [[rows[j][i]-scale*(i == j) for j in range(n)] for i in range(2, n)]
    matrix += [[int(j % 2 == i) for j in range(n)] for i in range(2)]
    weights = solve(matrix, [0]*(n-2)+[1, 1])  # twice the joint masses
    for i, column in enumerate(zip(*rows, strict=True)):
        assert weights[i] > 0 and dot(weights, column) == weights[i]*scale
    correct = sum(w*HITS[int(i >= n-2)][i % 2] for i, w in enumerate(weights))
    return *weights[-2:], correct/240-Fraction(7, 12)


def activation(rows, scale):
    # Remove the top states. Solve the complete transient chain for mean time.
    block = [r[:-2] for r in rows[:-2]]
    matrix = [[scale*(i == j)-x for j, x in enumerate(row)] for i, row in enumerate(block)]
    times = solve(matrix, [scale]*len(block))
    assert all(t >= 1 for t in times)
    survival = [1]*len(block)
    denom = 2
    for n in range(1, 129):
        survival = [dot(r, survival) for r in block]
        denom *= scale
        hit = denom-survival[0]-survival[1]
        assert (hit > 0) == (n >= len(block)//2)
        if n == 1:
            assert hit == sum(sum(r[-2:]) for r in rows[:2])
    return (times[0]+times[1])/2, hit*10**20//denom


def pair(x):
    return x.numerator, x.denominator


def check_tests(details):
    cases = product(range(2, 7), RATES, COINS)
    with (ROOT/"tests.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "k rn rd s an ad bn bd gn gd wn wd hit128".split()
        for (k, rate, s), data in zip(cases, table, strict=True):
            rows, scale = kernel(k, rate, s)
            a, b, gain = distribution(rows, scale)
            mean, hit = activation(rows, scale)
            expected = (k, *rate, s, *pair(a), *pair(b), *pair(gain), *pair(mean), hit)
            assert tuple(map(int, data)) == expected, (k, rate, s)
            if details and s == 5 and gain > 0:
                print("k,r,1/32 gain,wait,hit128", k, rate, gain, mean, hit)


def odds_margin(k, n, den, rare):
    # Rebuild the transition for an even observation followed by switching.
    a, b = EVEN[0]*(den-n), EVEN[1]*n
    c, d = EVEN[0]*n, EVEN[1]*(den-n)
    scale = 120*den
    if rare:
        # Multiply by the adjugate of (I-U) on the left.
        assert (scale-a)*(scale-d) > b*c
        a, b, c, d = ((scale-d)*a+b*c, (scale-d)*b+b*d,
                      c*a+(scale-a)*c, c*b+(scale-a)*d)
    x = y = 1
    for _ in range(k-1):
        x, y = a*x+b*y, c*x+d*y
    return x-2*y


def check_controls(details):
    sizes = [2, 3, 4, 5, 6, 7, 8, 9, 10, 16, 24, 32, 48, 64]
    den = 10**48
    prev = 0
    with (ROOT/"controls.csv").open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "k random run".split()
        for k, data in zip(sizes, table, strict=True):
            size, random, run = map(int, data)
            assert size == k and prev < random < den//6 and 0 <= run < random
            prev = random
            for rare, n in ((False, run), (True, random)):
                if k == 2 and not rare:
                    assert n == 0 and odds_margin(k, 0, den, rare) < 0
                else:
                    assert odds_margin(k, n, den, rare) >= 0
                    assert odds_margin(k, n+1, den, rare) < 0
            if details:
                print("k,random,run", k, random, run)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    check_tests(details)
    check_controls(details)
    print("666 verified 450 stationary and activation cases, 14 threshold pairs")
