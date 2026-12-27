"""409. Exact shape changes and sufficient and defeating speed budgets."""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}


def reference(m):
    size = m*m
    terms = (size+1)//2
    h = [0]*(4*size+1)
    for a, b, c, d in product(range(-m, m+1), repeat=4):
        h[a*a+b*b+c*c+d*d] += 1
    for i, j in product(range(terms), repeat=2):
        h[2*(i+j)+1] -= 16
    h[2] -= 24
    return h, (2*m+1)**4+16*terms**2+24


def distortion(h):
    length = len(h)-1
    folded = [h[0]+h[-1]]+h[1:-1]

    def flags(value):
        return int(abs(value)*10**8), int(value == 0), int(abs(value) <= 4)

    for a in (F(0), *(F(1, 2**k) for k in (20, 14, 10, 7, 5))):
        p, q = a.numerator, a.denominator
        weights = [p**j*q**(length-1-j) for j in range(length)]
        denominator = sum(weights[::2])
        for n in range(1, 101):
            total = sum(w*c for w, c in zip(weights, h[n:]))
            integral = -a*h[n-1]+(1-a*a)*F(total, q**(length-1))
            period = sum(w*folded[(n+j) % length] for j, w in enumerate(weights))
            samples = -a*folded[n-1]+F(period, denominator)
            yield a, n, int(n in PRIMES), *flags(integral), *flags(samples)


def weighted(h, sampled):
    j = len(h)-1
    if sampled:
        h = [h[0]+h[j]]+h[1:j]
    bounds = {}
    for n in range(1, j//4+1):
        distances = range(1-j//2, j//2+1) if sampled else range(-n, j-n+1)
        value = sum(F(h[(n+t) % len(h)]**2, t*t) for t in distances if t)
        bounds[n] = value*F(121, 49) if sampled else value
    return bounds


def lower(h, bounds, relative, free):
    def safe(k, threshold):
        for n, value in bounds.items():
            d2 = F(n*n if relative else 1, 4**k)
            gap = threshold if n in PRIMES else abs(h[n])*(1-5*d2/4)-threshold
            if gap <= 0 or d2*value >= gap*gap:
                return False
        return True

    for k in range(1, 25):
        for threshold in ((4, 6) if free else (4,)):
            if safe(k, threshold):
                return k, threshold
    return 0, 0


def upper(h, scale, relative, rms, free):
    target = 8 if free else 4
    for k in range(24, 0, -1):
        for n in range(2, (len(h)-1)//4+1):
            if n not in PRIMES:
                continue
            g2 = F((1+rms)*(n*n if relative else 1), 4**k)
            coefficient = F(abs(h[n-1]+h[n+1]), 2)-scale*g2/6
            if g2 < n*n and coefficient > 0 and g2*coefficient**2 > target**2:
                return k, n
    return 0, 0


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    records = []
    for m in (4, 7, 8, 10):
        h, scale = reference(m)
        for sampled in (0, 1):
            bounds = weighted(h, sampled)
            for rel, rms, free in product((0, 1), repeat=3):
                lo = lower(h, bounds, rel, free)
                hi = upper(h, scale, rel, rms, free)
                records.append((m, sampled, rel, rms, free, *lo, *hi))
    save("margins.csv", "M sampled relative rms free lower_k threshold upper_k n", records, 64)
    save("distortions.csv", "a n prime integral_scaled integral_zero integral_dark "
         "sampled_scaled sampled_zero sampled_dark", list(distortion(h)), 600)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
