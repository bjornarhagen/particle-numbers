"""232. Independent rate calculations and modular overlap counts."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 80


def rows(key):
    p = HERE/(key+".csv")
    if not p.is_file():
        folder, file = {"adjoint": ("221-adjoint", "bounds"),
                        "response": ("230-resonance", "bounds"),
                        "terms": ("226-restricted", "controls"),
                        "shifts": ("189-perturb", "shifts")}[key]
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


WINDOWS = [(-1, 1, 2), (-1, 5, 7), (-5, -1, 4), (3, 7, 21)]


def chance(n, m, window, halve=False):
    # Grid offsets shifted by the window's lower endpoint. Unfold all the
    # translates to a single infinite line, using common integer units.
    u, v, den = window
    den *= (2 if halve else 1)
    assert -n*den < 2*u < 2*v < n*den
    period = lcm(n, m)
    unit = den*period**2
    xa = u*(period//n)**2
    xb = v*(period//n)**2
    ya = u*(period//m)**2
    yb = v*(period//m)**2
    step = unit//period
    hit = 0
    for j in range((xa-yb)//step, (xb-ya)//step+1):
        hit += max(0, min(xb, yb+j*step)-max(xa, ya+j*step))
    return Q(hit*(n*m//period), unit)


def verify(details):
    establish_pi()
    adj = {k: Box.cell(r) for k, r in table("adjoint", "item").items()}
    wave = {k: Box.cell(r) for k, r in table("response", "item").items()}
    constants, controls = table("constants", "item"), table("controls", "test")
    failed = []

    def check(key, box):
        box.match(constants.pop(key))
        return box
    def score(key, error, weak=False):
        row = controls.pop(key)
        Box(error).match(row)
        good = error >= 0 if weak else error > 0
        assert int(row["passed"]) == good
        if not good:
            failed.append(key)
    def interior(key, box, left, right):
        score(key, min(box.lo-Q(left), Q(right)-box.hi))
    def common(key, x, y):
        score(key+"_match", min(x.hi, y.hi)-max(x.lo, y.lo), True)

    data, = [r for r in rows("shifts") if r["input"] == "sin" and int(r["power"]) == 44]
    assert data["passed"] == "1"
    err = Q(data["radius"])
    dt = check("time", Box(data["center"])+Box(-err, err))
    dl = check("phase", dt/PI/4)
    interior("time", dt, "-2.22", "-2.20")
    interior("phase", dl, "-.177", "-.175")
    x = check("lambda", T/PI/4)
    k = int(x.lo*2**40)+1
    if k % 2 == 0:
        k += 1
    dyad = Q(k, 2**40)
    check("dyadic", Box(dyad))
    score("dyadic_inside", x.hi-dyad)
    assert dyad > x.lo and dyad*2**40 == k and (dyad*2**39).denominator == 2
    score("dyadic_order", 39)

    b, b2, i, i2 = (wave[w] for w in ("b1", "b2", "i1", "i2"))
    star = Box.cell(table("terms", "test")["gamma_star"])
    K, A, S = (adj[w] for w in ("numerator", "norm_B", "S0"))
    G = check("G", i/b)
    beta = check("beta", b2/b)
    delta = check("delta", (i2-G*b2)/b)
    D = check("D", star-G)
    interior("D", D, "2.9", "3.1")
    interior("beta", beta, "4.2", "4.4")
    interior("delta", delta, 5, 17)
    score("positive", min(item.lo for item in (b, b2, delta, D, S, K, A)))
    C = check("C", K/S)
    Lg = check("Lg", K/(S.square()+A.square()*D.square()).sqrt())
    H = check("H0", K/(S.square()+A.square()*(i2/b2-star).square()).sqrt())
    common("C", C, adj["C0"])
    common("Lg", Lg, wave["generic_cost"])
    common("H0", H, wave["near_cost"])
    common("G", G, wave["generic_ratio"])
    score("reversal", H.lo-Lg.hi)

    weights = {}
    rates = rows("rates")
    assert len(rates) == 4
    for index, row in zip((10, 5, 2, 1), rates, strict=True):
        t = Q(row["t"])
        assert t == Q(1, index)
        assert row["side"] == ("below" if t < Lg.lo else "above")
        score(f"level_{index}", min(C.lo-t, max(Lg.lo-t, t-Lg.hi)))
        y = (K.square()*index**2-S.square()).sqrt()/A
        weights[index] = y/abs(D.square()-y.square())
        scaled = weights[index]*8/PI
        rate = scaled*delta
        y.match(row, "Y_lo", "Y_hi")
        scaled.match(row, "scaled_lo", "scaled_hi")
        rate.match(row, "R_lo", "R_hi")
        if index == 10:
            interior("low_rate", rate, 1, 5)
    interior("low_ratio", weights[5]/weights[10], Q(13, 5), Q(31, 10))
    interior("high_ratio", weights[2]/weights[1], Q(13, 2), Q(17, 2))
    score("cross", weights[2].lo-weights[5].hi)

    data = rows("covariance")
    actual = {(r["family"], int(r["window"]), int(r["n"]), int(r["m"])): r for r in data}
    assert len(data) == len(actual) == 2211
    def compare(family, idx, n, m):
        row = actual.pop((family, idx, n, m))
        u, v, den = WINDOWS[idx]
        d = Q(v-u, den)
        e = n*m//lcm(n, m)
        joint = chance(n, m, WINDOWS[idx])
        cov = joint-d*d/(n*m)
        limit = 2*e*d/m**2
        assert (joint, cov, limit) == tuple(Q(row[k]) for k in ("joint", "covariance", "bound"))
        return joint, cov, limit

    sieve = set(range(3, 98, 2))
    for p in range(3, 10, 2):
        sieve.difference_update(range(p*p, 98, 2*p))
    assert len(sieve) == 24
    for label, factor in (("odd", 1), ("twice", 2)):
        ids = sorted(factor*p for p in sieve)
        for idx, (a, b, c) in enumerate(WINDOWS):
            prefix = f"{label}_{idx}_"
            d = Q(b-a, c)
            mean = sum(d/n for n in ids)
            second = mean
            bounds, biases, scaled_errors = [], [], []
            for j, m in enumerate(ids):
                for n in ids[:j]:
                    joint, cov, bound = compare(label, idx, n, m)
                    second += 2*joint
                    bounds.append(bound-abs(cov))
                    biases.append(abs(cov))
                    if factor > 1:
                        target = chance(n//2, m//2, WINDOWS[idx], True)
                        scaled_errors.append(abs(target-joint))
            variance = second-mean**2
            check(prefix+"mean", Box(mean))
            check(prefix+"variance", Box(variance))
            score(prefix+"upper", (5 if factor == 1 else 9)*mean-variance, True)
            score(prefix+"positive", variance)
            score(prefix+"dependence", max(biases))
            score(prefix+"covariance", min(bounds), True)
            if factor == 2:
                score(prefix+"rescale", -max(scaled_errors), True)
    for n in (5, 11, 23):
        joint, cov, bound = compare("shared", 0, n, 2*n)
        assert joint == Q(1, 4*n)
        score(f"shared_{n}", min(abs(cov)-Q(1, 2*n*n), bound-abs(cov)))
    assert not controls and not constants and not actual
    if details:
        print("232 verified four levels and 2,211 covariance rows. Misses:", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
