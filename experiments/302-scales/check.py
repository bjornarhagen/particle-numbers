"""302. Verify target lists by recurrence and coefficients by signed sums."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from pathlib import Path


def read(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        yield from rows


def targets(limit, kind):
    if kind == "double":
        return [2**i for i in range(limit.bit_length())]
    seq = {"lucas": [1, 3], "pell": [1, 2]}.get(kind, [1, 2])
    while seq[-1] <= limit:
        seq.append(seq[-2] + seq[-1]*(2 if kind == "pell" else 1))
    return seq[:-1]


def split_value(n, channel):
    # At the largest frequency d the smaller frequencies sum to < d/2.
    count = 0
    for d in reversed(channel):
        if 2*abs(n) > d:
            count += 1
            n -= d if n > 0 else -d
    return Q(1, 6**count) if not n else 0


def single_lights(seq, limit):
    radii = [sum(seq[:i]) for i in range(len(seq)+1)]

    @cache
    def ways(i, n):
        if n > radii[i]:
            return 0
        if not i:
            return 1
        return sum(w*ways(i-1, abs(n-t*seq[i-1])) for t, w in [(-1, 1), (0, 6), (1, 1)])

    total = ways(len(seq), 0)
    lit = {n for n in range(1, limit+1) if 24*ways(len(seq), n) > total}
    ways.cache_clear()
    return lit


def verify(limit, kind, masks):
    seq = targets(limit, kind)
    if kind == "single":
        return single_lights(seq, limit)
    k = 2 if kind == "double" else 3
    parts = [seq[j::k] for j in range(k)]
    for part in parts:
        assert all(y >= 3*x for x, y in zip(part, part[1:]))
    peak = sum(Q(4, 3)**len(part) for part in parts)/k
    degree = max(map(sum, parts))
    targets_in, targets_out = [], []
    weak = 0
    for n in range(1, limit+1):
        v = Q(sum(split_value(n, c) for c in parts), k)
        if n in seq:
            targets_in.append(v)
            assert v >= Q(1, 6*k)
            assert v*(1-Q(n, 8*limit)) > Q(1, 24)
            weak += v*(1-Q(n, 2*seq[-1])) <= Q(1, 24)
        else:
            targets_out.append(v)
            assert v <= Q(1, 36)
    top = targets_in[-1]/2
    assert top <= Q(1, 24) and (k != 2 or top == Q(1, 24))
    expected = (limit, kind, len(seq), degree, peak, min(targets_in), max(targets_out),
                0, 0, 0, 0, 0, weak, top)
    assert next(masks) == list(map(str, expected))
    return set(seq)


def check(details):
    masks = read("masks.csv", "limit rule factors degree peak min_target max_other "
                 "extra missed fine_extra fine_missed coarse_extra coarse_missed coarse_top")
    compare = read("recurrences.csv", "limit rule extra first_extra missed first_missed")
    misses = []
    for limit in (16, 64, 256, 1024, 4096):
        fib = set(targets(limit, "fib"))
        for name in ("fib", "lucas", "pell", "double", "single"):
            got = verify(limit, name, masks)
            extra, missing = got-fib, fib-got
            early = min(extra, default="")
            row = (limit, name, len(extra), early, len(missing), min(missing, default=""))
            assert next(compare) == list(map(str, row))
            if name == "single":
                if early != 4 or missing:
                    misses.append((limit, name))
            elif name != "fib":
                assert extra and missing
            if details:
                print(limit, name, "extra", len(extra), "missed", len(missing))
    assert next(masks, None) is None and next(compare, None) is None
    print("302 checked 20 split masks and 25 comparisons. Misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
