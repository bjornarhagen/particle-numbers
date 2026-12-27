"""Independent checks of the mixed integral, coefficients and phases."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 80


def rows(key):
    p = HERE/(key+".csv")
    if not p.is_file():
        folder, file = {"adjoint": ("221-adjoint", "bounds"),
                        "bands": ("226-restricted", "bands"),
                        "terms": ("226-restricted", "controls"),
                        "rays": ("212-equality", "rays"),
                        "limits": ("212-equality", "limits")}[key]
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
PI = Box(Q(314159265358979323846, 10**20), Q(314159265358979323847, 10**20))


def establish_pi():
    def series(n):
        a = Q(0)
        for j in range(19, -1, -1):
            a += Q((-1)**j, (2*j+1)*n**(2*j+1))
        return Box(a, a+Q(1, 39*n**39))
    z = 16*series(5)-4*series(239)
    assert PI.lo < z.lo < z.hi < PI.hi


def clock(halfwidth):
    window = Box(T.mid()-halfwidth, T.mid()+halfwidth)/(4*PI)
    denom = 2*lcm(window.lo.denominator, window.hi.denominator)
    center = int(window.mid()*denom)
    width = int((window.hi-window.mid())*denom)
    assert center-width == window.lo*denom and center+width == window.hi*denom
    best = denom
    pos, reach = 0, 0
    for j in range(1, 10**6+1):
        pos = (pos+center) % denom
        reach += width
        sep = min(pos, denom-pos)-reach
        if sep <= 0:
            return j, Q(best, denom)
        best = min(best, sep)
    return 10**6+1, Q(best, denom)


def phase(phi):
    nearest = (phi.mid()/PI.mid()+Q(1, 2))//1
    x = phi-nearest*PI
    z = down(x.mid(), 1 << 64)
    assert abs(z) <= 2
    r = abs(x-z).hi+Q(1 << 33, factorial(33))
    sign = 1-2*(nearest % 2)
    def evaluate(odd):
        v = Q(1)
        for k in range(32-odd, 1, -2):
            v = 1-z*z*v/(k*(k-1))
        center = sign*v*(z if odd else 1)
        return Box(center-r, center+r).rounded()
    return evaluate(1), evaluate(0)


def moments(*, common_width=False):
    grid = {k: [Box(0)] for k in "IRPLM"}
    for r in rows("rays"):
        if r["slabs"] == "128":
            for key, arr in grid.items():
                assert int(r["step"]) == len(arr)
                arr.append(Box.cell(r, key+"lo", key+"hi")/(1 << 72))
    limits = {r["item"]: Box.cell(r)/(1 << 72)
              for r in rows("limits") if r["slabs"] == "128"}
    for key, arr in grid.items():
        assert len(arr) == 79
        assert (arr[78]-limits[key].lo).lo == (arr[78]-limits[key].hi).hi == 0

    q, r, p, m = [grid[key] for key in "IRPM"]
    t = [Box(Q(k, 16)) for k in range(78)] + [T]
    def l2(a, b):
        width = t[b]-t[a]
        base = 17*width/8
        u, v = q[b]-q[a], r[b]-r[a]
        # The plan first bounds r,u separately. In the last block this
        # gives 3w_hi-w_lo instead of 2w_hi in each upper endpoint.
        extra = 0 if common_width else 17*(width.hi-width.lo)/128
        return (base+u-3*v).hi/8+extra, (base+v-3*u).hi/8+extra

    mids, tail_q, tail_p = [Q(0)], Q(0), [Q(0)]
    for j in range(78):
        loss = Q(1)
        for k in range(20, 0, -1):
            loss = 1-Q(j, 64*k)*loss
        w = t[j+1].hi-t[j].lo
        cap = Q(17, 16)*w
        current = Box(q[j+1].lo-cap, q[j].hi+cap)
        mids.append(current.mid())
        a, b = l2(j, j+1)
        assert min(a, b) >= 0
        radius = min(abs(p[j]).hi, abs(p[j+1]).hi)+2*root(a*b)[1]
        tail_q += w*(loss*(current.hi-current.lo)/2)**2
        tail_p.append(tail_p[-1]+w*loss**2*radius**2)

    mids.append(Q(0))
    center = sum(m[j]*(mids[j]-mids[j+1]) for j in range(1, 79))
    err = root(tail_q*l2(0, 78)[0])[1]
    interval = center+Box(-err, err)
    def bh(width):
        total = Q(0)
        for lo in range(0, 78, width):
            hi = min(lo+width, 78)
            total += root((tail_p[hi]-tail_p[lo])*l2(lo, hi)[1])[1]
        return total
    return limits, interval, bh(4), bh(78)


def audit(details):
    establish_pi()
    terms = {k: Box.cell(v) for k, v in table("terms", "test").items()}
    adj = {k: Box.cell(v) for k, v in table("adjoint", "item").items()}
    ref = {int(r["n"]): Box.cell(r, "B_low", "B_high")
           for r in rows("bands") if r["type"] == "single"}
    assert sorted(ref) == list(range(65))
    bdata = table("bounds", "item")
    checks = table("controls", "test")
    failed = []
    def value(tag, x):
        x.match(bdata.pop(tag))
        return x
    def score(tag, margin):
        r = checks.pop(tag)
        Box(margin).match(r)
        assert int(r["passed"]) == (margin > 0)
        if margin <= 0:
            failed.append(tag)
    def between(key, x, a, b):
        score(key, min(x.lo-Q(a), Q(b)-x.hi))

    limits, aq, groups, all_steps = moments()
    _, tighter, grouped_tight, total_tight = moments(common_width=True)
    assert aq.lo <= tighter.lo <= tighter.hi <= aq.hi
    assert grouped_tight < groups and total_tight < all_steps
    value("bP_grouped", Box(groups))
    value("bP_full", Box(all_steps))
    err = min(groups, all_steps)
    f = value("F", value("aQ", aq)+Box(-err, err))
    P, d, s, k, z = [adj[k] for k in ("P", "d", "s", "k", "Z")]
    D, M, L = [limits[k] for k in "IML"]
    assert P.intersects(limits["P"])
    b1 = value("b1", d*(P-2*k/s)/2)
    b2 = value("b2", d*(2*k*D/s-L)/4)
    i1 = value("i1", -z*d/s-2*M)
    i2 = value("i2", z*d*D/(2*s)+f-1)
    between("b1", b1, ".9", 1)
    between("b2", b2, "3.9", "4.5")
    assert b1.lo > 0 and b2.lo > 0
    star = terms["gamma_star"]

    def cost(y):
        bias = abs(star-y)*adj["norm_B"]
        return adj["numerator"]/(bias.square()+adj["S0"].square()).sqrt()
    ordinary = value("generic_ratio", i1/b1)
    base = value("generic_cost", cost(ordinary))
    between("generic_ratio", ordinary, "-7.3", "-6.7")
    between("generic_cost", base, ".29", ".37")
    ratios = [value(name, (t*i1+i2)/(t*b1+b2))
              for t, name in enumerate(("ratio_zero", "ratio_one"))]
    near = value("ratio_hull", Box(min(x.lo for x in ratios), max(x.hi for x in ratios)))
    limit = value("near_cost", cost(near))
    score("ratio_below", (near-ordinary).lo)
    score("ratio_above", (2*star-near-ordinary).lo)
    score("cost_separated", (limit-base).lo)
    score("cost_gap", (limit-base).lo-Q(1, 50))

    sizes = []
    for prefix, h in [("", 10), ("wide_", 6)]:
        count, gap = clock(Q(1, 10**h))
        assert count > 1 and gap > 0
        value(prefix+"N", Box(count))
        value(prefix+"delta", Box(gap))
        sizes.append(count)
    score("density", sizes[0]-10000)
    score("widened", sizes[0]-sizes[1])

    def sign(x):
        return (x.lo > 0)-(x.hi < 0)
    data = rows("phases")
    assert len(data) == 64
    counts = {"first": [], "second": []}
    for n, row in enumerate(data, 1):
        assert int(row["n"]) == n
        q = Q(n, 4)
        sn, cs = phase(T*q)
        first = b1*sn/q
        second = first+b2*cs/(q*q)
        for key, x in (("sin", sn), ("cos", cs), ("B", ref[n]), ("first", first), ("second", second)):
            x.match(row, key+"_lo", key+"_hi")
            if key in counts:
                verdict = sign(ref[n])*sign(x)
                counts[key].append(verdict)
                assert verdict == int(row[key+"_status"])
        if n != 20:
            continue

        score("no_free_node", -sn.hi-Q(3, 5))
        predicted = value("pole", -b2/b1)
        actual = value("z20", sn*q/cs)
        score("distance", 1-abs(predicted-actual).hi)
        x1 = value("X_first", d*sn/5)
        y1 = value("Y_first", x1*P/2)
        x2 = value("X_second", x1-d*cs*D/50)
        y2 = value("Y_second", y1-d*cs*L/100)
        for name, index in (("linear", 383), ("damped", 399), ("free", 400)):
            freq = (Box(index)/16).sqrt()
            x0 = value("X_"+name, d*phase(freq*T)[0]/freq)
            b0 = value("B_"+name, -x0*k/s)
            score(name, -Q(3, 25)-b0.hi)
            if name == "linear":
                linearx, linearb = x0, b0
        x = terms["X_20"]
        y = value("change_slope", terms["Y_20"])
        shift = value("change_shift", (linearx-x)*k/s)
        assert value("corrected", linearb+y+shift).intersects(ref[n])
        for name, item in (("slope", y), ("shift", shift)):
            score(name+"_positive", item.lo)
            score(name+"_alone", -(linearb+item).hi)
        for name, u, v, true in (("X", x1, x2, x), ("Y", y1, y2, y), ("B", first, second, ref[n])):
            a = value(name+"_error1", abs(true-u))
            b = value(name+"_error2", abs(true-v))
            score(name+"_improvement", (a-b*(4 if name == "B" else 1)).lo)
        score("sign_miss", (-second*ref[n]).lo)

    for name, items in counts.items():
        for v, desc in enumerate(("wrong", "open", "right"), -1):
            value(name+"_"+desc, Box(items.count(v)))
    score("more_signs", counts["second"].count(1)-counts["first"].count(1))
    assert not bdata and not checks
    if details:
        print("Verified all 64 frequencies and both spacing tests. Misses:", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
