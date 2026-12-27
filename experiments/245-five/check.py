"""245. Replay the angular bounds and invert the synthetic endpoint matches."""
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


PI = Box(Q(157, 50), Q(22, 7))


def ordinates(n, v, center):
    # Complex powers of v+i yield independent cotangents for j=1..4.
    a, b = Q(1), Q(0)
    seq = {}
    for m in range(1, 5):
        a, b = v*a-b, a+v*b
        seq[m] = a/b
        seq[-m] = -a/b
    return [Q(1, 3)+Q(9, 4)*seq[j-center]/(n+j) if j != center else None
            for j in range(5)]


def verify_alias(row):
    n = int(row["N"])
    x, y = [ordinates(n, Q(row["cot"+key]), i) for key, i in (("A", 0), ("B", 3))]
    u, v = x[1]-x[2], y[1]-y[2]
    if not u or not v:
        assert len(row) == 18 and sum(not cell for cell in row.values()) == 15
        return [-1]*5

    # Compare using normalized coordinates prior to solving for the offset.
    x[0] = x[1]+u*(y[0]-y[1])/v
    y[3] = y[1]+v*(x[3]-x[1])/u
    assert [Q(row[f"{label}{i}"]) for label in "AB" for i in range(5)] == x+y
    left, right = x[0]-Q(1, 3), (y[3]-Q(1, 3))/2
    slope, offset = u/v, (x[2]*y[1]-x[1]*y[2])/v
    assert (left, right, offset, slope) == tuple(Q(row[h]) for h in ("wA", "wB", "offset", "scale"))
    aligned = [(x[i]-x[1])*v == (y[i]-y[1])*u for i in range(4)]
    discrepancy = (x[4]-offset-slope*y[4])/u
    assert Q(row["extra"]) == discrepancy
    return [slope, min(Q(1, 4)-abs(z) for z in (left, right)), int(all(aligned)),
            max(abs(x[i]-y[i]) for i in range(4)), discrepancy-Q(1, 10)]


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

    anchors = table("scales", "item")
    old = table("ordinal", "item")
    s, c, a = [Box.cell(old[k]) for k in ("sine", "cosine", "amplitude")]
    lam, b, d, delta = [Box.cell(anchors[k]) for k in ("lambda", "beta", "D", "delta")]
    score("branch", min(lam.lo-Q(387, 1000), Q(97, 250)-lam.hi))
    spacing = min(abs(j*lam-k).lo for j in range(1, 5) for k in range(3))
    record("spacing", Box(spacing))
    score("spacing", spacing-Q(1, 10))
    score("positive", min(a.lo, d.lo, delta.lo))
    width = record("half_width", delta/d/2)
    pole = record("pole", -b)
    z = record("return", width+pole)
    score("room", width.lo-Q(1, 2))
    for name, val in (("second_root", z), ("pole", pole)):
        other = Box.cell(old[name])
        score(name, min(other.hi, val.hi)-max(other.lo, val.lo), True)
    score("separate", z.lo-pole.hi-Q(1, 4))
    score("negative", -record("phase_shift", 1-3*lam).hi)

    c2 = 2*c*c-1
    c3 = 4*c*c-3
    sine = [None, s, 2*c*s, (4*c*c-1)*s, 4*c*s*c2]
    for index in range(1, 5):
        record("sin"+str(index), sine[index])
    score("sines", min(s.lo, sine[2].lo, -sine[3].hi, -sine[4].hi))
    t = [None, c/s, c2/sine[2], c*c3/sine[3]]
    fifth = record("fifth", -(2*t[1]+Box(1)/sine[4])/(t[1]-t[2]))
    score("fifth", fifth.lo-Q(3, 20))
    # Confirm the unshortened fifth formula without relying on cancellation.
    t4 = (2*c2*c2-1)/sine[4]
    direct = (t4-t[2]-2*t[1])/(t[1]-t[2])
    assert direct.hi >= fifth.lo and fifth.hi >= direct.lo

    limits = []
    for i, j, k, l in combinations(range(5), 4):
        if i:
            continue
        pattern = f"{j-i}{k-j}{l-k}"
        gaps = [j-i, l-k, k-i, l-j]
        ratio = record("ratio_"+pattern, sine[gaps[0]]/sine[gaps[2]]*sine[gaps[1]]/sine[gaps[3]])
        score("sign_"+pattern, -ratio.hi if pattern in ("112", "211") else ratio.lo)
        if pattern == "111":
            slope = 2*PI*s/c
        else:
            slope = abs(3*t[3]-t[1])*PI*(2 if pattern == "121" else 1)
        independent = abs(PI*sum(m*t[m]*sign for m, sign in zip(gaps, (1, 1, -1, -1))))
        assert independent.hi >= slope.lo and independent.lo <= slope.hi
        record("slope_"+pattern, slope)
        score("slope_"+pattern, slope.lo)
        total = 2*sum(Box(1)/abs(sine[m]) for m in gaps)
        record("noise_"+pattern, total)
        level = record("limit_"+pattern, 2*total/a/slope)
        limits.append(level.hi)
        score("safe_"+pattern, Q(4, 5)-level.hi)
    score("twice", max(limits)*2-1)
    trials = rows("aliases")
    assert len(trials) == 8
    expected = {(n, p, q) for n in (1 << 12, 1 << 24)
                for p in (Q(1, 3), Q(3, 8)) for q in (Q(1, 3), Q(3, 8))}
    for row in trials:
        n, p, q = int(row["N"]), Q(row["cotA"]), Q(row["cotB"])
        expected.remove((n, p, q))
        index = 2*int(p > Q(1, 3))+int(q > Q(1, 3))
        values = verify_alias(row)
        for tag, value in zip(("scale", "inside", "match", "raw", "extra"), values):
            score(f"{tag}_{n}_{index}", value)
    assert not checks and not notes and not expected
    if details:
        print("245 checked the four gap patterns and eight synthetic aliases. Misses:", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
