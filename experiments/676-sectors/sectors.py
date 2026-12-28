"""Follow the full state and compare with a causal two-bit update."""

from cmath import exp, phase
from fractions import Fraction as Q
from itertools import product
from math import isqrt, pi, sqrt, tau
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent
RATIOS = [(0, 1), (1, 2), (1, 4), (1, 3), (2, 5), (3, 8),
          (5, 12), (1, 7), (8, 21), (13, 34), (0, 0)]


def observe(a):
    path = [sum(v*exp(1j*k*tau*j/192) for k, v in a.items()) for j in range(192)]
    assert min(map(abs, path)) > .18
    turns = sum(phase(z/path[i-1]) for i, z in enumerate(path))/tau
    assert abs(turns-round(turns)) < 1e-10

    def intensity(k):
        return sum(abs(z)**2*exp(-1j*k*tau*j/192) for j, z in enumerate(path))/192

    stat = (intensity(1)**2*intensity(2).conjugate()).imag
    assert abs(stat) > 1
    return round(turns), int(stat > 0)


def paths():
    with (ROOT/"tests.csv").open("w", newline="") as f:
        log = csv.writer(f, lineterminator="\n")
        log.writerow("n sector shift step input carrier observed predicted extra".split())
        for n, sector, shift in product((-2, 0, 2), range(4), range(3)):
            g = exp(-1j*(2*sector-1)*pi/8)
            a = {n+h: v*exp(1j*(.71+.39*(n+h))*shift)
                 for h, v in zip((-1, 0, 1), (.5*g, sqrt(1.6), 1.5*g))}
            carrier = n
            initial, extra = observe(a)
            b = initial-carrier
            wrong_next = 1-extra
            for step, m in enumerate([0]+[2, -1, 0, -3, 1, 1]*2):
                if step:
                    a = {j+m: c*exp(-1j*(j+m)**2*pi/4) for j, c in a.items()}
                    carrier += m
                    b, extra = extra, 1-b
                prediction = carrier+b
                result, measured = observe(a)
                assert prediction == result and extra == measured
                if step == 1:
                    assert carrier+wrong_next != result
                log.writerow([n, sector, shift, step, m, carrier, result, prediction, measured])


def word(y, r, length):
    bits = []
    for k in range(length):
        x = (y+k*r) % 1
        assert x not in (Q(1, 4), Q(3, 4))
        bits.append(x < Q(1, 4) or x > Q(3, 4))
    return tuple(bits)


def controls():
    with (ROOT/"controls.csv").open("w", newline="") as f:
        log = csv.writer(f, lineterminator="\n")
        log.writerow("numerator denominator length words per_label".split())
        for a, b in RATIOS:
            scale = 10**16
            r = Q(a, b) if b else Q(isqrt(2*scale**2), scale)-1
            for length in [*range(1, 25), 32, 64]:
                cuts = sorted({(y-k*r) % 1 for k in range(length) for y in (Q(1, 4), Q(3, 4))})
                cuts.append(cuts[0]+1)
                if not b:
                    assert min(y-x for x, y in zip(cuts, cuts[1:])) > Q(128, scale)
                words = {word((x+y)/2, r, length) for x, y in zip(cuts, cuts[1:])}
                per = max(sum(w[0] == label for w in words) for label in (True, False))
                assert len(words) == 2*per == 2*min(length, (2*r).denominator)
                log.writerow([a, b, length, len(words), per])

    nominal, actual = [word(Q(-1, 8), x, 25) for x in (Q(1, 4), Q(1, 4)+Q(1, 130))]
    assert next(k for k in range(25) if nominal[k] != actual[k]) == 17
    # Perturb the center. Compare a previous, current and next winding.
    examples = []
    for y in (0., .125):
        seq = []
        for k in (-1, 0, 1):
            v = exp(1j*pi*(y+k/4))
            seq.append(int((4/3)*(v.real**2/4+v.imag**2) < 1))
        examples.append(seq)
    assert examples == [[1, 1, 1], [1, 1, 0]]
    print("676 clock disagreement at 17, perturbed histories", examples)


if __name__ == "__main__":
    paths()
    controls()
