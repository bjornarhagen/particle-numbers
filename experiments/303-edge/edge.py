"""Compare a moving detector with the critical-radius threshold."""
import cmath
import csv
from fractions import Fraction as F
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent


def designs():
    for m in (8, 16, 32, 64, 128):
        yield m, F(0), True
        for denom in (8, 6, 4):
            for sign in (-1, 1):
                yield m, F(sign, denom), True
    for m in (256, 1024, 4096):
        for s in (-1, 1):
            for offset in (0, 65, 69, 72):
                yield m, F(s, 6)+F(s*offset-100, 100*m), False


def measure(m, x, full):
    modes = []
    for k in range(1, m+1):
        freq = 2*k*k/(1+math.sqrt(1+2*(k/m**2)**2))
        shift = (freq/m**2)**2/2
        phase = 2*float(k*x % 1)+shift
        factor = cmath.exp(1j*math.pi*phase)*math.sin(math.pi*shift)/math.pi
        modes.append((k*k, shift, factor))

    def value(n):
        return abs(sum(a/((n-k2)+delta) for k2, delta, a in modes))

    end = m*m
    inputs = range(1 if full else end-1, end+1)
    readings = {n: value(n) for n in inputs}
    margin = {n: (1 if math.isqrt(n)**2 == n else -1)*(v-2/math.pi)
              for n, v in readings.items()}
    assert min(map(abs, margin.values())) > 2e-11
    misses = [n for n in inputs if margin[n] < 0]
    extra = min((margin[n] for n in inputs if n < end-1), default="")
    return (m, x, len(inputs), len(misses), min(misses, default=""), extra,
            readings[end], readings[end-1], math.tau*m*margin[end], math.tau*m*margin[end-1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with (BASE/"offsets.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("M x inputs wrong first_wrong other_margin square neighbor "
                        "G_square G_neighbor".split())
        for config in designs():
            writer.writerow(measure(*config))
