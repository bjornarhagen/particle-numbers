"""Classify pairs of late observation times from the incoming paths in 299."""
import csv
from fractions import Fraction as F
from pathlib import Path

BASE = Path(__file__).resolve().parent
SOURCE = BASE/"rays.csv"
if not SOURCE.exists():
    SOURCE = BASE.parent/"299-transient"/"rays.csv"


def local_checks():
    err = F(1, 32)
    force = 4096-err
    assert F(1, 8)-err-2*8**2/(4*force) > 0
    assert (F(1, 2)-err)**2/2 > err
    # Divide by z² and put 1/z <= sqrt(32) in the two positive terms.
    assert 32*(1+err)+8*8-force < 0
    for p in (0, -3):
        for q in (0, 3):
            assert 1+p*p > 0 and -1-q*q < 0
            turns = int(q-1 > 0)-int(p+1 > 0)
            assert turns == -1+(p < 0)+(q > 0)
    for count in range(7):
        x = 1
        path = [(x, 1)]
        for _ in range(count):
            for f in (-2, 0):
                speed = 1-f*f
                path.append((x, 1+f))
                change = speed*F(2, abs(speed))
                assert change == (-2 if f else 2)
                x += change
                path.append((x, 1+f))
        assert path[-1] == path[0]
        turns = -1
        for (x, y), (u, v) in zip(path, path[1:]):
            if x*u < 0 and y == v == -1:
                turns += 1 if u > x else -1
        assert turns == -1-count


def sign(r, prefix, pad):
    lo, hi = (int(r[prefix+k]) for k in ("low", "high"))
    assert lo <= hi
    return int(lo > pad)-int(hi < -pad)


def table():
    with SOURCE.open(newline="") as input_file:
        data = list(csv.DictReader(input_file))
    assert [int(r["l"]) for r in data] == list(range(403))
    for label, prefix, pad in (("point", "", 0), ("cell", "cell_", 0), ("padded", "", 100000)):
        signs = [(sign(r, prefix, pad), sign(r, "opposite_"+prefix, pad)) for r in data]
        if not pad:
            assert signs[256] == (-1, 1)
        for grid, sample in (("all", signs[1:]), ("even", signs[2::2]), ("odd", signs[1::2])):
            all_turns = sum(a*b > 0 for a, b in sample)
            three = sample.count((-1, 1))
            clockwise = sample.count((1, -1))
            unresolved = sum(a*b == 0 for a, b in sample)
            assert len(sample) == all_turns+three+clockwise+unresolved
            yield label, grid, len(sample), all_turns, three, clockwise, unresolved


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    local_checks()
    with (BASE/"sectors.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("test grid pairs all_integers three_first clockwise_first unresolved".split())
        writer.writerows(table())
