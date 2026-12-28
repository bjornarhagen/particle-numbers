"""Maximal prior odds, run probabilities and an eight-step exhaustive check."""

import csv
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**80
HAZARDS = (F(0), F(1, 50), F(1, 27), F(1, 10), F(1, 6), F(1, 5),
           F(23, 100), F(3, 13), F(1, 4), F(1, 2))
OBS = (((34, 16), (38, 32), (46, 64), (2, 8)), ((72, 48), (48, 72)))
HEADER = "code num den n r run next upper eight".split()


def eight(h, law):
    # Each leaf stores the two regime-conditional masses of that history.
    flip, stay = h.numerator, h.denominator-h.numerator

    def gain(a, b, steps):
        if not steps:
            return max(a-2*b, 0)
        total = 0
        for p, q in law:
            u, v = a*p, b*q
            total += gain(stay*u+flip*v, flip*u+stay*v, steps-1)
        return total

    return F(gain(1, 1, 8), 8*(120*h.denominator)**8)


def bounds(code, h):
    law = OBS[code]
    checked = eight(h, law)
    p, q = (F(count, 120) for count in law[0])

    def event(a, b):
        return (1-h)*p*a+h*q*b, h*p*a+(1-h)*q*b

    def odds(z, ratio=p/q):
        post = ratio*z
        return ((1-h)*post+h)/(h*post+1-h)

    if odds(2) <= 2:
        assert checked == 0
        return (0,)*6
    a = b = F(1)
    n = 0
    masses = [a]
    while a <= 2*b:
        a, b = event(a, b)
        n += 1
        masses.append(a)
    first = (a-2*b)/8
    a, b = event(a, b)
    later = (a-2*b)/8
    r = 0
    if h:
        u = (1-h)/h
        for _ in range(128):
            u = odds(u)
        assert 2 < odds(u) <= u
        after_weak = odds(u, F(*law[1]))
        while after_weak <= 2:
            after_weak = odds(after_weak)
            r += 1
        assert r <= n
        upper = masses[r]*(1-2/u)/8
    else:
        upper = F(1, 8)
    assert max(first, later, checked) <= upper
    assert (checked > 0) == (n <= 8)
    if n <= 8:
        assert checked >= first
    if n < 8:
        assert checked >= later
    return (n, r, floor(SCALE*first), floor(SCALE*later),
            ceil(SCALE*upper), floor(SCALE*checked))


def save(name, near):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        for code, cutoff in enumerate((F(3, 13), F(1, 6))):
            grid = [cutoff-F(1, 10**i) for i in (2, 4, 8, 12, 16)] if near else HAZARDS
            for h in grid:
                writer.writerow((code, h.numerator, h.denominator, *bounds(code, h)))


if __name__ == "__main__":
    save("tests.csv", False)
    save("controls.csv", True)
