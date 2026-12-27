"""302. Build spatial weights by multiplying finite Fourier series."""
from collections import Counter
import csv
from fractions import Fraction as F
from pathlib import Path


def modes(name, limit):
    if name == "double":
        x = 1
        while x <= limit:
            yield x
            x *= 2
        return
    u, v = (2, 1) if name == "lucas" else (0, 1)
    for _ in range(2 if name in ("fib", "single") else 1):
        u, v = v, u+(2 if name == "pell" else 1)*v
    while u <= limit:
        yield u
        u, v = v, u+(2 if name == "pell" else 1)*v


def product(frequencies):
    # Ignore a common denominator of 6 per factor until normalization.
    a = Counter({0: 1})
    for d in frequencies:
        out = Counter()
        for n, weight in a.items():
            out[n-d] += weight
            out[n] += 6*weight
            out[n+d] += weight
        a = out
    return a


def test(limit, name):
    seq = list(modes(name, limit))
    channels = {"double": 2, "single": 1}.get(name, 3)
    parts = [product(seq[i::channels]) for i in range(channels)]
    if channels > 1:
        assert all(p[0] == 6**len(seq[i::channels]) for i, p in enumerate(parts))
    peak = sum(F(sum(p.values()), p[0]) for p in parts)/channels
    degree = max(max(p) for p in parts)
    values = {n: sum(F(p[n], p[0]) for p in parts)/channels for n in range(1, limit+1)}
    lit = {n for n, y in values.items() if 24*y > 1}
    fib = set(modes("fib", limit))
    extra, missed = lit-fib, fib-lit
    compare = (limit, name, len(extra), min(extra, default=None), len(missed),
               min(missed, default=None))
    if channels == 1:
        return None, compare
    mask = [limit, name, len(seq), degree, peak, min(values[n] for n in seq),
            max(y for n, y in values.items() if n not in seq)]
    for q in (None, 8*limit, 2*seq[-1]):
        active = lit if q is None else {n for n, y in values.items() if 24*y*(q-n) > q}
        mask.extend((len(active-set(seq)), len(set(seq)-active)))
    mask.append(values[seq[-1]]/2)
    return mask, compare


def save(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    records = [test(limit, name) for limit in (16, 64, 256, 1024, 4096)
               for name in ("fib", "lucas", "pell", "double", "single")]
    save("masks.csv", "limit rule factors degree peak min_target max_other "
         "extra missed fine_extra fine_missed coarse_extra coarse_missed coarse_top",
         (mask for mask, _ in records if mask))
    save("recurrences.csv", "limit rule extra first_extra missed first_missed",
         (compare for _, compare in records))
    print("302 tested", len(records), "combinations of range and mask")
