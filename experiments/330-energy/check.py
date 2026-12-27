"""Replay the energy comparisons, using the full exponent and height integrals."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from pathlib import Path


BASE = Path(__file__).resolve().parent


def table(name, header):
    with (BASE / name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        return list(rows)


@cache
def exponential(x):
    # Horner's rule through degree 512. Bound successive tail ratios.
    lo = F(1)
    term = x/F(513)
    for k in range(512, 0, -1):
        lo = 1+lo*x/k
        term *= x/F(k)
    assert x > 0 and 2*x < 514
    return lo, lo+2*term


def constants():
    def atan(d):
        y = F(0)
        for k in range(14, -1, -1):
            y = F(1, 2*k+1)-y/d**2
        return y/d

    upper = 4*(atan(2)+atan(3))
    lower = upper-4*(F(1, 31*2**31)+F(1, 31*3**31))
    assert 314159 < 100000*lower < 100000*upper < 314160
    assert 16 == F(5, 2)**2*2*F(32, 25)
    assert 1144*1000*1001 < 2**84
    assert 2500*exponential(F(6))[0] > 1001**2
    assert 4*2**126*exponential(F(15))[0] > upper*25*1001**5*10**28


def verify_budgets(details):
    guesses = {0: 12, 24: 12, 26: 12, 28: 12, 29: 14, 30: 16, 40: 34, 100: 145}
    expected = {(j, m) for j in range(42, 63, 10) for m in set(guesses) | {60, 80}}
    times = {}
    misses = []
    rows = table("budgets.csv", "j m T")
    assert len(rows) == len(expected) == 30
    for row in rows:
        j, m, t = map(int, row)
        expected.remove((j, m))
        assert 12 <= t <= 160
        # At T and T−1 compare exp(5t/4) with π times the required factor.
        ratio = F(10**m*25*1001**5, 4*2**(3*j))
        assert exponential(F(5*t, 4))[0] >= ratio*F(314160, 100000), row
        if t > 12:
            assert exponential(F(5*(t-1), 4))[1] < ratio*F(314159, 100000), row
        if j == 42 and m in guesses and guesses[m] != t:
            misses.append((j, m, "expected", guesses[m], "found", t))
        times[j, m] = t
    assert not expected
    for (j, m), t in times.items():
        for (i, n), u in times.items():
            if i >= j and n <= m and u > t:
                misses.append(("nonmonotone", j, m, i, n))
    if details:
        for j in (42, 52, 62):
            print("330 budget exponent and time at j", j,
                  sorted((m, t) for (i, m), t in times.items() if i == j))
    return misses


def height_integrals(p, a, b, rule):
    def integral(power):
        # Integrate t^power from 0 to 1, t = fractional height.
        assert power > -1
        return 1/(1+power)

    heights = [F(2, 1+F(v, u)**2) for u, v in ((a, b), (b, a))]
    assert sum(heights) == 2
    cube = derivative = F(0)
    for height, scale in zip(heights, (a, b), strict=True):
        inverse_width = 1 if rule == "equal" else scale
        slope = p*inverse_width
        cube += 2*height**3*integral(2-F(1, p))/slope
        derivative += 2*height**2*slope*integral(1+F(1, p))
    return cube, derivative


def verify_profiles(details):
    variants = {(1, 1), (1, 2), (2, 1), (3, 2), (5, 4)}
    powers = {1, 2, 3, 4, 6}
    rules = ("equal", "adjusted")
    expected = {(p, a, b, r) for a, b in variants for p in powers for r in rules}
    rows = table("profiles.csv", "p a b widths I D ratio")
    assert len(rows) == len(expected) == 50
    misses, ratios = [], {}
    for row in rows:
        p, a, b = map(int, row[:3])
        rule = row[3]
        key = p, a, b, rule
        expected.remove(key)
        mass, cost = height_integrals(*key)
        factor = mass*cost/F(64, 25)
        assert [mass, cost, factor] == list(map(F, row[4:])), row
        if not (factor == 1 if p == 2 and a == b else factor > 1):
            misses.append(("optimum", key))
        ratios[key] = factor
    assert not expected
    for a, b in sorted(variants):
        for p in sorted(powers):
            saving = ratios[p, a, b, "equal"]-ratios[p, a, b, "adjusted"]
            if not (saving == 0 if a == b else saving > 0):
                misses.append(("width", a, b, p))
        for r in rules:
            order = sorted((ratios[p, a, b, r], p) for p in powers if p != 2)
            if order[0][1] != 3 or order[0][0] == order[1][0]:
                misses.append(("alternative", a, b, r))
        if details:
            print("330 p=2 heights proportional to", a*a, b*b, "cost ratios",
                  *(str(ratios[2, a, b, rule]) for rule in rules))
    return misses


def checks():
    for d in (0, F("0.1"), F(1, 1 << 80)):
        for offset in (d, 0, -d):
            # The π coefficient of either image is six modulo eight.
            images = [(6, d+2*offset), (6, d-2*offset)]
            level = sum(F(1, 2) for image in images if image == (6, -d))-1
            if d:
                assert level == (F(-1, 2) if offset else -1)
            else:
                assert level == 0
    for q in (-64, 64):
        for side in (-1, 1):
            speed = side*F(1, 4)+side*q*F(1, 2)
            orientation = side*(1 if speed > 0 else -1)
            assert speed and orientation*q > 0
    for q in (-65, 64):
        r = -1-q
        assert 1+q+r == 0 and abs(q-r) == 129
        for size in (F(1, 1 << 12), F(1, 1 << 40)):
            for height in (size, -size):
                for speed in (size, -size):
                    # Eliminate the first increment via x=height−y.
                    y = (speed+q*height)/(q-r)
                    x = height-y
                    assert -q*x-r*y == speed
                    actual = speed+q*x*x+r*y*y
                    assert x+y == height and actual*speed > 0
                    assert 10*abs(actual-speed) < size
                    tied = height*(2-height)/4
                    assert tied*height > 0 and (tied*speed < 0) == (height != speed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    constants()
    checks()
    misses = verify_budgets(args.details)+verify_profiles(args.details)
    print("330 verified 30 energy budgets, 50 profile pairs and internal controls. Misses", misses)
