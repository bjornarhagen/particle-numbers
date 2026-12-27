"""249. Three calibrated readings, conditional on a scalar response test."""
import csv
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "scales": "232-subsequences/constants.csv", "ordinal": "236-ordinal/constants.csv",
}
SCALE = 1 << 80


def read(tag):
    path = HERE/(tag+".csv")
    if not path.exists():
        path = HERE.parent/FILES[tag]
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def write(tag, keys, rows):
    with (HERE/(tag+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(keys.split())
        out.writerows(rows)


def enclosed(z):
    return F(floor(z[0]*SCALE), SCALE), F(ceil(z[1]*SCALE), SCALE)


def point(x):
    return F(x), F(x)


def add(*vals):
    return sum(x for x, _ in vals), sum(y for _, y in vals)


def times(c, a):
    return (c*a[0], c*a[1]) if c >= 0 else (c*a[1], c*a[0])


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def mul(a, b):
    v = [x*y for x in a for y in b]
    return min(v), max(v)


def div(a, b):
    assert b[0]*b[1] > 0
    return mul(a, (1/b[1], 1/b[0]))


def abs_range(a):
    return (0 if a[0] <= 0 <= a[1] else min(map(abs, a)), max(map(abs, a)))


def square(z):
    lo, hi = abs_range(z)
    return lo**2, hi**2


def inputs(name):
    return {r["item"]: (F(r["lower"]), F(r["upper"])) for r in read(name)}


def run():
    constants, checks = [], []
    def note(name, x):
        constants.append((name, *enclosed(x)))
        return x

    def test(name, x, weak=False):
        checks.append((name, *enclosed(point(x)), int(x >= 0 if weak else x > 0)))

    lam = inputs("scales")["lambda"]
    old = inputs("ordinal")
    sin, cos, a = [old[k] for k in ("sine", "cosine", "amplitude")]
    test("branch", min(lam[0]-F(".387"), F(".388")-lam[1]))
    test("positive", min(sin[0], cos[0], a[0]))
    for family, offset, span, target in (
            ("spacing", F(0), range(1, 5), F(".1")),
            ("origin", F(".1"), range(3), F(".09"))):
        for j in span:
            x, y = add(point(offset), times(j, lam))
            dist = min(x-floor(x), 1+floor(x)-y)
            note(f"{family}_{j}", point(dist))
            test(f"{family}_{j}", dist-target)

    pair = times(2, mul(sin, cos))
    t1 = note("t1", div(cos, sin))
    t2 = note("t2", div(sub(square(cos), square(sin)), pair))
    diff, other = sub(t2, t1), div(point(-1), pair)
    test("overlap", min(diff[1], other[1])-max(diff[0], other[0]), True)
    note("difference", diff)
    note("identity", other)
    cot = {1: t1, 2: t2, -1: times(-1, t1), -2: times(-1, t2)}
    near, more = [], []
    cases = ((0, 1, [2]), (1, 2, [0]), (0, 2, [1]),
             (0, 3, [1, 2]), (-1, 2, [0, 1]))
    for r, s, common in cases:
        x = times(s-r, lam)
        base = floor(x[0])
        test(f"integer_{r}_{s}", min(x[0]-base, base+1-x[1]))
        for j in common:
            key = f"{r}_{s}_{j}"
            gap = note(f"gap_{key}", sub(cot[j-r], cot[j-s]))
            direction = 1 if s-r == 2 else -1
            test(f"sign_{key}", times(direction, gap)[0])
            d = note(f"shift_{key}", sub(x, point(base+int(direction < 0))))
            level = note(f"level_{key}", div(gap, d))
            test(f"threshold_{key}", F("2.6")-level[1])
            if s-r == 1:
                near.append(level)
                value = note(f"balance_{key}", sub(gap, mul(d, level)))
                test(f"balance_{key}", min(-value[0], value[1]), True)
            else:
                more.append(level)

    best = note("maximum", (max(x[0] for x in near+more), max(x[1] for x in near+more)))
    test("weak_threshold", best[0]-F("2.5"))
    test("upper", F("2.55")-best[1])
    test("adjacent", min(x[0] for x in near)-max(x[1] for x in more))
    test("nonadjacent", F("1.1")-max(x[1] for x in more))
    write("constants", "item lower upper", constants)
    write("controls", "test lower upper passed", checks)
    print("249 misses:", [key for key, _, _, ok in checks if not ok])
    print("Requirement Lg'/a < -2.6 remains untested.")


if __name__ == "__main__":
    run()
