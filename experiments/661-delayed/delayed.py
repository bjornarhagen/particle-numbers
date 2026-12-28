"""Enclose two schedules with a shared parity history and separate fresh cuts."""

import csv
from fractions import Fraction as F
from itertools import accumulate
from math import ceil, floor, gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
Q = 8000
COUNT = 2*Q+1
A = F(19, 20)
ERRORS = ((0, 0), (3, 2), (13, 2), (1, 2), (11, 2))
HEADER = "H n budget den lowA highA lowB highB lower upper".split()


def assign(i, parity):
    step = 19*i+parity*Q
    half_up = (abs(step)+10)//20
    return Q+(half_up if step >= 0 else -half_up)


DESTINATIONS = [(assign(i, 1), assign(i, -1)) for i in range(-Q, Q+1)]


def law(g):
    # Symmetry: the conditional law in B mirrors the one in A.
    factor = gcd(g, 100)
    stay, flip = (100-g)//factor, g//factor
    a = [0]*COUNT
    a[Q] = 1
    for n in range(1, 257):
        after = [0]*COUNT
        for value, (up, down) in zip(a, DESTINATIONS):
            if value:
                after[up] += value*3
                after[down] += value*2
        if g:
            a = [x*stay+y*flip for x, y in zip(after, reversed(after))]
        else:
            a = after
        if n in (128, 256):
            counts = [x*factor**n for x in a]
            assert sum(counts) == 500**n
            yield n, list(accumulate(counts, initial=0))


def categories(cumulative, mode, n, budget):
    e, f = (F(v, 1000) for v in ERRORS[budget])
    radius = A**n+(1-A**n)*(F(10, Q)+5*f*f)
    slope = A if mode else F(1)
    spread = slope*radius+(1-slope)*5*f*f+2*e
    den = cumulative[-1]
    a0 = a1 = b0 = b1 = 0
    for parity in (-1, 1):
        origin = F(1, 8)-(1-slope)*parity
        # Grid points i strictly outside the closed interval.
        first = ceil(Q*(origin-spread)/slope)
        last = floor(Q*(origin+spread)/slope)
        assert -Q < first <= last < Q
        a0 += cumulative[Q+first]
        a1 += den-cumulative[Q+last+1]
        b0 += den-cumulative[Q-first+1]
        b1 += cumulative[Q-last]
    return a0, a1, b0, b1


def bounds(den, a0, a1, b0, b1):
    uncertain_a = 2*den-a0-a1
    uncertain_b = 2*den-b0-b1
    assert min(a0, a1, b0, b1, uncertain_a, uncertain_b) >= 0
    fixed = 80*den+6*a0+16*a1+24*b0+4*b1
    return fixed, fixed+22*uncertain_a+28*uncertain_b


def main():
    with ((ROOT/"tests.csv").open("w", newline="") as delayed,
          (ROOT/"controls.csv").open("w", newline="") as direct):
        outputs = [csv.writer(f, lineterminator="\n") for f in (direct, delayed)]
        for writer in outputs:
            writer.writerow(HEADER)
        for g in (0, 2, 10, 50):
            for n, counts in law(g):
                for mode, writer in enumerate(outputs):
                    for j in range(len(ERRORS)):
                        mass = categories(counts, mode, n, j)
                        low, high = bounds(counts[-1], *mass)
                        writer.writerow((g, n, j, counts[-1], *mass, low, high))
            print(g, "percent switching complete", flush=True)


if __name__ == "__main__":
    main()
