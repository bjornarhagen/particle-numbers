"""Certify sufficient waiting times, compare pulse costs and test the slope rules."""
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
J = (42, 52, 62)
M = (0, 24, 26, 28, 29, 30, 40, 60, 80, 100)
PAIRS = ((1, 1), (2, 1), (3, 2), (5, 4), (1, 2))
POWERS = (1, 2, 3, 4, 6)


def exp_range(x):
    low = sum(x**k/factorial(k) for k in range(33))
    assert x/34 < F(1, 2)
    return low, low+2*x**33/factorial(33)


def check_constants():
    def pi_sum(n):
        return 4*sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for d in (2, 3) for k in range(n))

    assert F("3.14159") < pi_sum(12) < pi_sum(13) < F("3.14160")
    assert (4/F(5, 2))**2/2 == F(32, 25)
    assert F(1, 1000)-1144*F(1, 2**84) > F(1, 1001)
    assert exp_range(F(6))[0] > F(1001**2, 2500)
    assert 32*exp_range(F(15))[0]*2**126 > 10**28*25*8*F("3.14160")*1001**5


def budgets():
    lo, hi = exp_range(F(5, 4))
    low, high = F("3.14159"), F("3.14160")
    for j in J:
        c = F(32*2**(3*j), 25*8*1001**5)
        for m in M:
            for t in range(12, 161):
                if c*lo**t >= high*10**m:
                    if t > 12:
                        assert c*hi**(t-1) < low*10**m
                    yield j, m, t
                    break
                assert c*hi**t < low*10**m, (j, m, t)
            else:
                raise AssertionError((j, m))


def profiles():
    for p, (a, b), rule in product(POWERS, PAIRS, ("equal", "adjusted")):
        cube = derivative = F(0)
        for value in (a, b):
            height = F(2*value**2, a*a+b*b)
            width = F(1) if rule == "equal" else F(1, value)
            cube += 2*width*height**3/(3*p-1)
            derivative += 2*height**2*p**2/(width*(2*p+1))
        yield p, a, b, rule, cube, derivative, 25*cube*derivative/64


def controls():
    for d, s in product((F(0), F(1, 10), F(1, 2**80)), (-1, 0, 1)):
        offsets = []
        for j in (1, -1):
            # Compare p+2jT to -p, keeping the π coefficient separate.
            assert (4+4*j) % 8 == 0
            offsets.append(abs(2*d+2*j*s*d))
        assert max(offsets) < 1
        hits = offsets.count(0)
        assert hits == (2 if not d else abs(s))
        lower = -1+F(hits, 2)
        assert lower < 0 if d else lower == 0
    for sign in (1, -1):
        upper = F(1, 4)+2*64*sign*F(-1, 2)**2
        lower = -F(1, 4)-2*64*sign*F(1, 2)**2
        assert sign*upper > 0 and -sign*lower > 0
    for q, r in ((-65, 64), (64, -65)):
        def slope(f, h):
            return F(1, 4)+q*f*f+r*h*h

        assert slope(F(-1, 2), F(-1, 2)) == 0
        det = q-r
        assert det != 0
        for size, i, j in product((F(1, 2**12), F(1, 2**40)), (1, -1), (1, -1)):
            height, speed = i*size, j*size
            x, y = (-r*height-speed)/det, (q*height+speed)/det
            assert (x+y, -q*x-r*y) == (height, speed)
            f, h = x-F(1, 2), y-F(1, 2)
            assert 1+f+h == height
            assert slope(f, h)*j > 0 and abs(slope(f, h)-speed) < size/10
            same = (height-1)/2
            assert slope(same, same)*i > 0
            assert (slope(same, same)*j < 0) == (i != j)


def score(times, trials):
    misses = []
    waits = {(j, m): t for j, m, t in times}
    guesses = {0: 12, 24: 12, 26: 12, 28: 12, 29: 14, 30: 16, 40: 34, 100: 145}
    for m, guess in guesses.items():
        if waits[42, m] != guess:
            misses.append((42, m, "expected", guess, "got", waits[42, m]))
    for j in J:
        row = [waits[j, m] for m in M]
        if row != sorted(row):
            misses.append(("not increasing in energy", j))
    for m in M:
        col = [waits[j, m] for j in J]
        if col != sorted(col, reverse=True):
            misses.append(("not decreasing in j", m))
    costs = {(p, a, b, rule): r for p, a, b, rule, _, _, r in trials}
    for (p, a, b, rule), r in costs.items():
        if r < 1 or (r == 1) != (p == 2 and a == b):
            misses.append((p, a, b, rule, "optimum"))
        if rule == "equal":
            adjusted = costs[p, a, b, "adjusted"]
            if adjusted > r or (adjusted == r) != (a == b):
                misses.append((p, a, b, "width"))
        if p not in (2, 3) and r <= costs[3, a, b, rule]:
            misses.append((p, a, b, rule, "p=3"))
    return misses


def save(file, fields, rows):
    with (BASE / file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_constants()
    controls()
    times, trials = list(budgets()), list(profiles())
    save("budgets.csv", "j m T", times)
    save("profiles.csv", "p a b widths I D ratio", trials)
    print("330", len(times), "budgets and", len(trials), "profile pairs. Misses", score(times, trials))
