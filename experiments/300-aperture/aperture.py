"""300. Whole-circle averages by Fourier expansion of finite masks."""
import csv
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def pixels():
    for q in (4, 8, 16, 32, 64):
        pairs = Counter(i-j for i in range(q) for j in range(q))
        compare_first, blur_first = [], []
        for n in range(1, 2*q+1):
            parity = (-1)**n
            compare_first.append(parity * F(pairs[0], q))
            blur_first.append(parity * F(pairs[n], q)**2)
        good = lambda v: sum(abs(x) > F(1, 16) for x in v)
        first = next(i for i, x in enumerate(blur_first, 1) if abs(x) <= F(1, 16))
        yield (q, good(compare_first), good(blur_first), first,
               blur_first[first-1], blur_first[first])


def expand(weights, frequency):
    # Numerator of the product after multiplying by 1+cos, over twice
    # the old denominator.
    out = Counter()
    for k, a in weights.items():
        out[k-frequency] += a
        out[k] += 2*a
        out[k+frequency] += a
    return out


def sparse():
    current = expand({0: 1}, 1)
    for j in range(1, 10):
        top = 3**(j-1)
        q = 4*top
        extended = expand(current, 3*top)
        scale = 2**j
        assert current[0] == scale and extended[0] == 2*scale
        assert extended[3]*2 == extended[4]*4 == 2*scale
        assert all(extended[n] == 2*a for n, a in current.items())
        powers = {3**k for k in range(j+1)}
        target, false = [0]*3, [0]*3
        for n in range(1, 3*top+1):
            tests = (8*current[n] > 3*scale, 8*extended[n] > 6*scale,
                     8*current[n]*(q-n) > 3*q*scale)
            tally = target if n in powers else false
            for k, passed in enumerate(tests):
                tally[k] += passed
        first = min(n for n in powers if 8*current[n] <= 3*scale)
        largest = max(current[n] for n in range(1, 3*top+1) if n not in powers)
        peak = F(current[top], scale)
        # At frequency top, a shift by 1/(2*top) multiplies by exp(i*pi).
        yield (j, max(current), F(sum(a*a for a in current.values()), scale**2),
               target[0], false[0], first, F(largest, scale),
               target[1], false[1], target[2], false[2],
               peak*(q-top)/q, -peak, abs(-peak))
        current = extended


def save(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("pixels.csv", "q compare_first blur_first first_zero_allowed at_first at_next", pixels())
    save("sparse.csv", "depth degree sum_squared hits false first_miss max_other "
         "ideal_hits ideal_false blur_hits blur_false top_blur top_shift shift_length", sparse())
    print("300 compared two orders of measurement and nine finite masks")
