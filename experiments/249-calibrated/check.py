"""249. Enumerate all exceptional candidates and replay the signed exclusions."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 80


def rows(key):
    p = HERE/(key+".csv")
    if not p.is_file():
        folder, file = {"ordinal": ("236-ordinal", "constants"),
                        "scales": ("232-subsequences", "constants")}[key]
        p = HERE.parent/folder/(file+".csv")
    with p.open(newline="") as stream:
        return list(csv.DictReader(stream))


def table(key, column):
    data = rows(key)
    out = {x[column]: x for x in data}
    assert len(out) == len(data)
    return out


def down(x, base=GRID):
    return Q((base*x)//1, base)


def up(x):
    return -down(-x)


class Box:
    def __init__(self, left, right=None):
        self.lo = Q(left)
        self.hi = self.lo if right is None else Q(right)
        assert self.lo <= self.hi

    @staticmethod
    def cell(r, a="lower", b="upper"):
        return Box(r[a], r[b])

    def rounded(self):
        return Box(down(self.lo), up(self.hi))

    def match(self, row, a="lower", b="upper"):
        assert (down(self.lo), up(self.hi)) == (Q(row[a]), Q(row[b])), row

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        combo = [i*j for i in (self.lo, self.hi) for j in (y.lo, y.hi)]
        return Box(min(combo), max(combo))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        assert y.lo*y.hi > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __abs__(self):
        return Box(max(self.lo, -self.hi, 0), max(self.hi, -self.lo))

    def square(self):
        x = abs(self)
        return Box(x.lo*x.lo, x.hi*x.hi)


def limits():
    ordinary = {0, 1, 2}
    for r, s in combinations(sorted(ordinary), 2):
        yield r, s, ordinary-{r, s}
    for bad in ordinary:
        good = ordinary-{bad}
        implied = sum(good)-bad
        if implied != bad:
            yield min(bad, implied), max(bad, implied), good


def verify(details):
    notes, checks = table("constants", "item"), table("controls", "test")
    failed = []

    def record(name, bounds):
        bounds.match(notes.pop(name))
        return bounds

    def score(name, value, weak=False):
        row = checks.pop(name)
        Box(value).match(row)
        ok = value >= 0 if weak else value > 0
        assert int(row["passed"]) == int(ok)
        if not ok:
            failed.append(name)

    lam = Box.cell(table("scales", "item")["lambda"])
    order = table("ordinal", "item")
    s, c, a = [Box.cell(order[k]) for k in ("sine", "cosine", "amplitude")]
    score("branch", min(lam.lo-Q(387, 1000), Q(97, 250)-lam.hi))
    score("positive", min(s.lo, c.lo, a.lo))
    for j in range(5):
        for key, offset, minimum in (("spacing", 0, Q(1, 10)), ("origin", Q(1, 10), Q(9, 100))):
            if (not offset and j == 0) or (offset and j > 2):
                continue
            margin = min(abs(offset+j*lam-x).lo for x in range(-1, 4))
            record(f"{key}_{j}", Box(margin))
            score(f"{key}_{j}", margin-minimum)

    t = [None, record("t1", c/s), record("t2", (c*c-s*s)/s/c/2)]
    direct = record("difference", t[2]-t[1])
    sine = record("identity", Box(-1)/2/c/s)
    score("overlap", min(direct.hi, sine.hi)-max(direct.lo, sine.lo), True)

    def cotangent(i):
        assert 1 <= abs(i) <= 2
        return t[i] if i > 0 else -t[-i]

    first, rest = [], []
    for r, s0, common in limits():
        delta = s0-r
        raw = delta*lam
        offsets = [raw+i for i in range(-4, 4)]
        distance = min(abs(v).lo for v in offsets)
        score(f"integer_{r}_{s0}", distance)
        for j in common:
            tag = f"{r}_{s0}_{j}"
            gap = record("gap_"+tag, cotangent(j-r)-cotangent(j-s0))
            assert gap.lo*gap.hi > 0
            score("sign_"+tag, gap.lo if delta == 2 else -gap.hi)
            same = [v for v in offsets if (v*gap).lo > 0]
            shift = record("shift_"+tag, min(same, key=lambda v: abs(v).lo))
            assert 0 < raw.lo <= raw.hi < 2 and abs(shift).hi < 1
            level = record("level_"+tag, abs(gap)/abs(shift))
            score("threshold_"+tag, Q(13, 5)-level.hi)
            if delta > 1:
                rest.append(level)
            else:
                first.append(level)
                res = record("balance_"+tag, gap-level*shift)
                score("balance_"+tag, min(res.hi, -res.lo), True)
    assert len(first) == 2 and len(rest) == 5
    high = max(x.hi for x in first+rest)
    low = max(x.lo for x in first+rest)
    record("maximum", Box(low, high))
    score("weak_threshold", low-Q(5, 2))
    score("upper", Q(51, 20)-high)
    score("adjacent", min(x.lo-y.hi for x in first for y in rest))
    score("nonadjacent", Q(11, 10)-max(x.hi for x in rest))
    assert not notes and not checks
    if details:
        print("249 verified 7 signed exclusions. Misses:", failed)
        print("The derivative assumption is untested in this study.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
