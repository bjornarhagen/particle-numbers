"""Verify pair classes from interval endpoints and test local winding signs."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

BASE = Path(__file__).resolve().parent


def controls():
    # Clear denominators by multiplying the bounds by 32.
    q = 32*4096-1
    linear = 32*8
    assert 4*q*(4-1) > 2*linear**2
    assert (16-1)**2 > 2*32  # |f1+f2| > 15/32 gives z² > 1/32
    # At z²=1/32 the negative quadratic wins. After division
    # by z² both positive terms decrease for larger z.
    assert (q-33*32)**2 > 2*linear**2*32 and q > 33*32
    counts = []
    for a in (1, -2):
        for b in (-1, 2):
            up_slope, down_slope = 1+(a-1)**2, -1-(b+1)**2
            assert up_slope*down_slope < 0 < up_slope
            counts.append(int(a < 0)-int(b < 0))
    assert counts == [-1, 0, 0, 1]
    for pairs in range(7):
        x, y, total = 1, 1, -1
        for i in range(2*pairs):
            f = 0 if i % 2 else -2
            next_y = 1+f
            assert next_y == -y
            if x > 0:
                total += (next_y-y)//2
            run = (1-f*f)*(2 if f == 0 else F(2, 3))
            assert x+run == -x
            x += run
            y = next_y
        assert (x, y, total) == (1, 1, -1-pairs)


def classes():
    path = BASE/"rays.csv"
    if not path.is_file():
        path = BASE.parent/"299-transient"/path.name
    groups = {}
    with path.open(newline="") as f:
        rows = list(csv.reader(f))[1:]
    assert len(rows) == 403
    for i, row in enumerate(rows):
        index, *values = map(int, row)
        assert index == i and len(values) == 10
        if not i:
            continue
        for name, offset, gap in (("point", 0, 0), ("padded", 0, 100000), ("cell", 4, 0)):
            lo, hi, low, high = values[offset:offset+4]
            assert lo <= hi and low <= high
            if hi < -gap and low > gap:
                kind = 1
            elif lo > gap and high < -gap:
                kind = 2
            elif max(hi, high) < -gap or min(lo, low) > gap:
                kind = 0
            else:
                kind = 3
            if not gap and i == 256:
                assert kind == 1
            for grid in ("all", "odd" if i % 2 else "even"):
                groups.setdefault((name, grid), [0]*4)[kind] += 1
    return groups


def verify(details):
    controls()
    expected = classes()
    seen = set()
    with (BASE/"sectors.csv").open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == "test grid pairs all_integers three_first clockwise_first unresolved".split()
        for name, grid, n, *fields in rows:
            key = name, grid
            assert key not in seen
            seen.add(key)
            assert list(map(int, fields)) == expected[key]
            assert sum(expected[key]) == int(n) == (402 if grid == "all" else 201)
            if details:
                print(name, grid, "same, -+, +-, unresolved", expected[key])
    assert seen == expected.keys()

    def opposite(name, grid):
        return sum(expected[name, grid][1:3])

    for name, same, split, rest in (("point", 232, 137, 33), ("cell", 208, 132, 62)):
        assert expected[name, "all"][::3] == [same, rest]
        assert opposite(name, "all") == split
    # Report each new prediction separately, preserving any misses.
    for name, guess in (("point", [68, 69]), ("cell", [66, 66])):
        observed = sorted(opposite(name, grid) for grid in ("odd", "even"))
        print(name, "opposite pairs", observed, "prediction", guess, observed == guess)
    n = opposite("padded", "all")
    print("padded opposite pairs", n, "prediction <132", n < 132)
    print("306 checked 9 sign tables and local controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
