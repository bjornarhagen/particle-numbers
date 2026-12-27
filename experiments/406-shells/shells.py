"""406. Build one lamp from four signed square modes and a fixed reference."""
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
RADII = (Fraction(1), Fraction(7, 8), Fraction(1, 2))
# Scoring labels only. The same reference serves the entire range.
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}


def prepare(m):
    size = m*m
    k = (size-1)//2
    full, nonzero, nonnegative, shorter, half, baseline = [
        [0]*(4*size+1) for _ in range(6)]
    for a, b, c, d in product(range(-m, m+1), repeat=4):
        n = a*a+b*b+c*c+d*d
        full[n] += 1
        if a and b and c and d:
            nonzero[n] += 1
        if min(a, b, c, d) >= 0:
            nonnegative[n] += 1
        largest = max(abs(a), abs(b), abs(c), abs(d))
        if largest < m:
            shorter[n] += 1
        if largest <= m//2:
            half[n] += 1
    for i, j in product(range(k+1), repeat=2):
        baseline[2*(i+j)+1] += 16
    baseline[2] += 24
    coefficients = [x-y for x, y in zip(full, baseline)]
    normalizer = (2*m+1)**4 + 16*(k+1)**2 + 24
    assert sum(full)+sum(baseline) == normalizer
    rows = []
    for n in range(1, size+1):
        altered = [shell[n]-baseline[n] for shell in (nonzero, nonnegative, shorter, half)]
        extra = sum(coefficients[n+4*size-2::4*size-2])
        rows.append((m, n, int(n in PRIMES), full[n], baseline[n],
                     coefficients[n], *altered, extra))
    return rows, coefficients, normalizer


def bits(limit):
    step = Fraction(1)
    count = 0
    while step > limit:
        step /= 2
        count += 1
    return count


def measure(m, coefficients, normalizer, radius):
    size = m*m
    samples = 4*size
    sigma = 8*radius**size/normalizer
    threshold = sigma**2/4
    p = bits(sigma/(160*size))
    b = bits(sigma**2/16)

    def amplitude(n, spacing):
        return sum(coefficients[k]*radius**k for k in range(n, samples+1, spacing))/normalizer

    lights = {}
    for n in range(1, size+1):
        full = amplitude(n, samples)
        short = amplitude(n, samples-2)
        assert full == coefficients[n]*radius**n/normalizer
        if n == 2:
            assert short == 16*radius**samples/normalizer
            alias = short**2
        else:
            assert short == full
        if full:
            lights[n] = full**2
    dimmest = min(lights.values())
    tied = [n for n, light in lights.items() if light == dimmest]
    return (m, radius, samples, normalizer, sigma, threshold, p, b, dimmest,
            min(tied), len(tied), alias, int(alias > threshold))


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    lamps, budgets = [], []
    for m in (4, 7, 8, 10):
        rows, h, c = prepare(m)
        lamps.extend(rows)
        budgets.extend(measure(m, h, c, r) for r in RADII)
    save("lamps.csv", "M n prime points subtract residual no_zero nonnegative "
         "one_less half extra", lamps, 229)
    save("budgets.csv", "M r J C sigma threshold p b minimum first ties "
         "shorter_two lit", budgets, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
