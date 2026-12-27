"""236. Independently audit asymptotic constants and comparison tests."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 80


def rows(key):
    p = HERE/(key+".csv")
    if not p.is_file():
        folder, file = {"adjoint": ("221-adjoint", "bounds"),
                        "response": ("230-resonance", "bounds"),
                        "terms": ("226-restricted", "controls"),
                        "scales": ("232-subsequences", "constants"),
                        "bands": ("226-restricted", "bands")}[key]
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


def root(x):
    assert x >= 0
    a = isqrt((x.numerator*GRID**2)//x.denominator)
    assert a*a <= x*GRID**2 < (a+1)**2
    return Q(a, GRID), Q(a+int(a*a != x*GRID**2), GRID)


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

    def sqrt(self):
        return Box(root(self.lo)[0], root(self.hi)[1])

    def mid(self):
        return (self.lo+self.hi)/2

    def intersects(self, other):
        return max(self.lo, other.lo) <= min(self.hi, other.hi)


T = Box(Q(48707084490, 10**10), Q(48707084492, 10**10))

def trig():
    x = T.mid()/4
    err = (T.hi-T.lo)/8+Q(5, 4)**25/factorial(25)
    def horner(odd):
        y = Q(1)
        for j in range(24-odd, 1, -2):
            y = 1-y*x*x/(j*(j-1))
        if odd:
            y *= x
        return Box(y-err, y+err).rounded()
    return horner(1), horner(0)


def ratio(block):
    certain = []
    for j in range(0, len(block), 4):
        a, b, c, d = block[j:j+4]
        if any(y is None for y in block[j:j+4]):
            certain.append(Box(0))
        elif (a-c).lo == (a-c).hi == 0 or (b-d).lo == (b-d).hi == 0:
            certain.append(Box(0))
        elif abs(a-c).lo and abs(b-d).lo:
            certain.append((b-a)*(d-c)/((c-a)*(d-b)))
    if len(certain) == 2:
        return Box(min(x.lo for x in certain), max(x.hi for x in certain))
    if len(certain) == 3:
        return Box(sorted(x.lo for x in certain)[1], sorted(x.hi for x in certain)[1])
    return None


def model(phase, u):
    # Cotangents as real over imaginary parts of powers of u+i.
    def product(a, b):
        return a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1]
    if phase.startswith("node"):
        z = (Q(1), Q(0))
        for _ in range(int(phase[4:])):
            z = product(z, (u, -1))
    else:
        z = (Q(phase), Q(1))
    for _ in range(12):
        yield z[0]/z[1] if z[1] else None
        z = product(z, (u, 1))


def verify(details):
    constants = table("constants", "item")
    controls = table("controls", "test")
    misses = []
    def value(key, x):
        x.match(constants.pop(key))
        return x
    def score(key, x, weak=False):
        record = controls.pop(key)
        Box(x).match(record)
        ok = x >= 0 if weak else x > 0
        assert ok == int(record["passed"])
        if not ok:
            misses.append(key)
    def interior(key, x, a, b):
        score(key, min(x.lo-Q(a), Q(b)-x.hi))
    def get(file, *names):
        data = table(file, "test" if file == "terms" else "item")
        return [Box.cell(data[k]) for k in names]

    L, D, delta, beta = get("scales", "lambda", "D", "delta", "beta")
    K, A, S = get("adjoint", "numerator", "norm_B", "S0")
    G, N, gap = get("response", "generic_ratio", "N", "delta")
    star, = get("terms", "gamma_star")
    interior("angle", L, ".387", ".388")
    g = star-G
    score("overlap", min(g.hi, D.hi)-max(g.lo, D.lo), True)
    score("signs", min(x.lo for x in (D, delta, beta, K, A, S)))
    z = value("second_root", delta/D/2-beta)
    value("pole", -beta)
    score("negative", min(-z.hi, beta.lo))
    assert gap.lo > 0 and N.lo == N.hi == 312047
    sep = min(abs(j*L-l).lo for j in range(1, 12) for l in range(0, 12))
    value("short_spacing", Box(sep))
    score("short_spacing", sep-Q(1, 20))

    sn, cs = trig()
    value("sine", sn)
    value("cosine", cs)
    norm = S.square()+(D*A).square()
    a = value("amplitude", 4*delta*A.square()*D*K/norm/norm.sqrt())
    d = Box(1-Q(242, 49*int(N.lo)**2), 1)
    threshold = value("threshold", a*sn/(cs+d))
    interior("sharp", threshold, Q(7, 5), 5)
    interior("coarse", threshold, 1, 6)
    slope = (1+cs.lo)/(cs.lo+d.lo)-1
    value("relative", Box(0, slope))
    score("relative", Q(1, 10**10)-slope, True)
    target = value("cross", Box(1)/(2*cs).square())
    interior("cross", target, 2, Q(11, 5))

    source = {int(row["n"]): Box.cell(row, "cost_low", "cost_high")
              for row in rows("bands") if row["type"] == "single"}
    assert sorted(source) == list(range(65))
    comparisons = rows("actual")
    assert len(comparisons) == 63
    def sign(i, noise):
        lhs = source[i]+Box(-noise, noise)/i
        rhs = source[i+1]+Box(-noise, noise)/(i+1)
        if lhs.hi < rhs.lo:
            return 1
        return 0 if lhs.lo >= rhs.hi else -1
    def count(i):
        assert int(i*L.lo) == int(i*L.hi)
        return int(i*L.lo)
    for i, row in enumerate(comparisons, 1):
        assert int(row["n"]) == i and int(row["wrap"]) == count(i+1)-count(i)
        assert int(row["raw"]) == sign(i, 0) and int(row["noisy"]) == sign(i, 1)
    for start in (4, 8, 16, 32):
        part = comparisons[start-1:2*start-1]
        value(f"wrap_{start}", Box(count(2*start)-count(start)))
        for key in ("noisy", "raw"):
            prefix = f"{key}_{start}"
            outcomes = [int(r[key]) for r in part]
            value(prefix, Box(outcomes.count(1), start-outcomes.count(0)))
            bad = sum((x == 0 and p["wrap"] == "1") or (x == 1 and p["wrap"] == "0")
                      for x, p in zip(outcomes, part))
            value(prefix+"_miss", Box(bad))
            if start == 32:
                if key == "noisy":
                    score("noisy", outcomes.count(-1)-16, True)
                else:
                    score("resolved", 16-outcomes.count(-1))
                    score("miss", 4-bad, True)

    robust = rows("robust")
    assert len(robust) == 66
    finite = close = 0
    for n, r in zip((1, 13, 25, 37, 49, 53), robust[:6], strict=True):
        assert r["model"] == "actual" and int(r["start"]) == n
        assert r["origin"] == r["noise"] == r["code"] == ""
        x = ratio([source[j] for j in range(n, n+12)])
        if x is None:
            assert r["lower"] == r["upper"] == ""
        else:
            finite += 1
            x.match(r)
        assert int(r["overlap"]) == (x is None or x.intersects(target))
        good = x is not None and abs(x-target).hi <= Q(1, 20)
        assert int(r["close"]) == good
        close += good
    score("finite", finite)
    score("none_close", -close, True)

    seen, positive, negative = set(), [], []
    for r in robust[6:]:
        u, n, mode, noise, code = Q(r["model"]), int(r["start"]), r["origin"], int(r["noise"]), r["code"]
        seen.add((u, n, mode, noise, code))
        assert n in (256, 4096, 65536) and noise in (0, 1)
        cots = list(model(mode, u))
        if u == 1:
            assert mode == "node0" and code == "missing"
            assert cots[::4] == [None]*3
        else:
            assert u == Q(3, 8)
            if mode in ("-1", "0", "1"):
                assert code == "plain" and None not in cots
            else:
                assert mode in ("node0", "node4", "node8") and code in ("large", "missing")
                assert cots.count(None) == 1 and cots[int(mode[4:])] is None
        block = []
        for j, x in enumerate(cots):
            if x is None:
                block.append(Box(10**6) if code == "large" else None)
            else:
                k = n+j
                block.append(Box((k*k+9*k*x+3*noise*(-1)**j)/(3*k*k)))
        y = ratio(block)
        assert y is not None and y.lo == y.hi
        y.match(r)
        if u == 1:
            assert y.hi == 0
        exact = Q(1, 2) if u == 1 else Q(73, 36)
        error = abs(y.lo-exact)
        assert int(r["overlap"]) == (error == 0)
        assert int(r["close"]) == (n*error < 100)
        if u == 1:
            negative.append(error)
        else:
            positive.append(Q(100, n)-error)
    assert len(seen) == 60
    score("synthetic", min(positive))
    score("aliased", min(negative))
    assert not constants and not controls
    if details:
        print("236 checked 63 edge records and 66 median controls. Misses:", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
