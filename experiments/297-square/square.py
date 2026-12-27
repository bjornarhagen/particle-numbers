"""A fixed reference wave tests a pure winding for squareness."""
from cmath import exp
import csv
from fractions import Fraction as F
from math import isqrt, pi, sin, sqrt
from pathlib import Path

BASE = Path(__file__).resolve().parent
LIMIT = 2/pi
LAWS = {"quadratic": None, "half": 0.5, "critical": 1/sqrt(2),
        "three_quarters": 0.75, "one": 1, "two": 2, "linear": None}


def controls():
    harmonic = sum(F(1, j) for j in range(1, 32))
    loss = 4*harmonic/(3*32)
    pi_lo, pi_hi = F(314, 100), F(22, 7)
    assert 2*F(1414, 1000)/pi_hi - loss - 2/pi_lo > F(9, 100)
    off = max(2*F(1415, 1000)/(3*pi_lo), 1/pi_lo)
    assert 2/pi_hi - off - loss > F(9, 100)
    for percent in (49, 50, 51):
        square, other = F(100-percent, 100), F(percent, 100)
        assert (square > F(1, 2)) == (percent < 50)
        assert (other > F(1, 2)) == (percent > 50)
        assert (square == other) == (percent == 50)


def samples():
    yield ("M", "top", "valid_sizes", "smallest", "first_edge", "last_edge")
    for m in range(2, 33):
        length = m*m
        truth = [isqrt(n)**2 == n for n in range(1, length+1)]
        for top in (1, -1):
            good = []
            for count in range(1, length+1):
                response = [0]*count
                for k in range(1, m+1):
                    response[k*k % count] += top if k == m else 1
                labels = [response[n % count] != 0 for n in range(1, length+1)]
                if labels == truth:
                    good.append(count)
                if count == length-1:
                    edge = abs(response[1]), abs(response[length % count])
            yield (m, top, len(good), min(good, default=""), *edge)


def mode(k, m, law, sign):
    if law in ("quadratic", "linear"):
        label = k*k if law == "quadratic" else k
        return lambda n: sign if n == label else 0
    radius = LAWS[law]*m*m
    frequency = 2*k*k/(1+sqrt(1+(k/radius)**2))
    shift = (frequency/(2*radius))**2
    # Keep the integer part away from the two trigonometric evaluations.
    strength = sign*exp(1j*pi*shift)*sin(pi*shift)/pi
    return lambda n: strength/((n-k*k)+shift)


def radius():
    yield ("M", "law", "top", "min_square", "max_other", "false", "first_false",
           "miss", "first_miss", "last_square", "neighbor")
    for m in (8, 16, 32, 64):
        for law in LAWS:
            for top in (1, -1):
                terms = [mode(k, m, law, top if k == m else 1) for k in range(1, m+1)]
                values = [abs(sum(term(n) for term in terms)) for n in range(1, m*m+1)]
                yes, no, false, miss = [], [], [], []
                for n, v in enumerate(values, 1):
                    assert abs(v-LIMIT) > 1e-8
                    lit = v > LIMIT
                    if isqrt(n)**2 == n:
                        yes.append(v)
                        if not lit:
                            miss.append(n)
                    else:
                        no.append(v)
                        if lit:
                            false.append(n)
                    if law == "linear":
                        assert lit == (n <= m)
                yield (m, law, top, min(yes), max(no), len(false), min(false, default=""),
                       len(miss), min(miss, default=""), values[-1], values[-2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    for generate in samples, radius:
        with (BASE/(generate.__name__+".csv")).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            for row in generate():
                writer.writerow(f"{v:.14g}" if isinstance(v, float) else v for v in row)
