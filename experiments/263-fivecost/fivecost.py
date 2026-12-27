"""263. Sharp five-reading lower bounds and matching residuals."""
import csv
from fractions import Fraction as F
from math import floor, ceil, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 1 << 80


def read_csv(name, study, filename="constants"):
    p = ROOT/(name+".csv")
    if not p.exists():
        p = ROOT.parent/study/(filename+".csv")
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


class Interval:
    def __init__(self, a, b=None):
        self.l = F(a)
        self.h = self.l if b is None else F(b)
        assert self.l <= self.h

    def __neg__(self):
        return Interval(-self.h, -self.l)

    def __abs__(self):
        return Interval(max(self.l, -self.h, F(0)), max(self.h, -self.l))

    def __add__(self, y):
        if not isinstance(y, Interval):
            y = Interval(y)
        return Interval(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Interval):
            y = Interval(y)
        a = [i*j for i in (self.l, self.h) for j in (y.l, y.h)]
        return Interval(min(a), max(a))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Interval):
            y = Interval(y)
        assert y.l*y.h > 0
        return self*Interval(1/y.h, 1/y.l)

    def __pow__(self, n):
        assert n >= 0
        q = Interval(1)
        for _ in range(n):
            q *= self
        return q

    def midpoint(self):
        return (self.l+self.h)/2



def root(x):
    assert x.l > 0
    return Interval(F(isqrt(floor(x.l*S*S)), S), F(1+isqrt(ceil(x.h*S*S)-1), S))


def peak(numbers):
    return Interval(max(v.l for v in numbers), max(v.h for v in numbers))


def least(numbers):
    return Interval(min(v.l for v in numbers), min(v.h for v in numbers))


def load(name, source, stem="bounds"):
    return {r["name"]: Interval(F(int(r["lo80"]), S), F(int(r["hi80"]), S))
            for r in read_csv(name, source, stem)}



def run():
    angles = {r["item"]: Interval(r["lower"], r["upper"]) for r in
              read_csv("angles", "236-ordinal")}
    amp = load("amplitude", "258-amplitude")
    phase = load("lattice", "259-single", "constants")
    a = load("gram", "251-gramrate")["a"]
    pi = Interval("3.14159", "3.14160")
    E = amp["Estar"]
    rows, tests = [], []
    def note(name, x):
        lo, hi = floor(S*x.l), ceil(S*x.h)
        rows.append((name, lo, hi))
        return Interval(F(lo, S), F(hi, S))

    def test(name, v, weak=False):
        tests.append((name, floor(S*v), ceil(S*v), int(v >= 0 if weak else v > 0)))

    def same(name, x, y):
        test(name, min(x.h, y.h)-max(x.l, y.l), True)

    s, c = angles["sine"], angles["cosine"]
    regular = note("four", a*pi*s*s/(1-2*c*c+c))
    test("four", regular.l-6)
    t = {i: phase[f"cot_{i}"] for i in range(1, 4)}
    t[4] = note("cot4", (t[2]*t[2]-1)/(2*t[2]))
    t.update({-i: -z for i, z in t.items()})
    costs, fits, trials = [], [], []

    for r in range(5):
        prefix = f"r{r}_"
        m = [k-r for k in range(5) if k != r]
        x = [t[k] for k in m]
        h = [1+q*q for q in x]
        v = [-pi*l*z for l, z in zip(m, h)]
        w = [Interval(0) for _ in m]
        for i, j, sign in ((0,1,1), (2,3,1), (0,2,-1), (1,3,-1)):
            change = Interval(sign)/(x[i]-x[j])
            w[i] += change
            w[j] -= change
        w = [note(prefix+"w"+str(i), z) for i, z in enumerate(w)]
        assert all(z.l*z.h > 0 for z in w)
        for i, vals in enumerate(([1]*4, x, h)):
            dot = note(prefix+"ann"+str(i), sum(p*q for p, q in zip(vals,w)))
            same(prefix+"zero"+str(i), dot, Interval(0))
        d, e, f = [j-i for i, j in zip(m, m[1:])]
        derivative = note(prefix+"psi", pi*(d*t[d]+f*t[f]-(d+e)*t[d+e]-(e+f)*t[e+f]))
        raw = note(prefix+"change", sum(p*q for p, q in zip(v,w)))
        same(prefix+"derivative", derivative, raw)
        assert derivative.l*derivative.h > 0
        delta = note(prefix+"signed", raw/sum(map(abs,w)))
        target = [delta if y.l > 0 else -delta for y in w]
        cost = note(prefix+"price", a*abs(delta)/2)
        costs.append(cost)

        # Interpolate the affine calibration plus phase term in 1,t,1+t².
        y = [p-q for p, q in zip(v, target)]
        b0 = (y[0]-y[1])/(x[0]-x[1])
        b1 = (y[1]-y[2])/(x[1]-x[2])
        k = note(prefix+"tilt", (b0-b1)/(x[0]-x[2]))
        gain = note(prefix+"gain", b0-k*(x[0]+x[1]))
        shift = note(prefix+"shift", y[0]-gain*x[0]-k*h[0])
        fits.append(gain)

        residuals = [v0-shift-gain*x0-k*h0 for x0,h0,v0 in zip(x,h,v)]
        for i, z in enumerate(residuals):
            same(prefix+"row"+str(i), z, target[i])
        price = note(prefix+"fitted", a*peak(list(map(abs,residuals)))/2)
        same(prefix+"fit", price, cost)

        if r not in (1, 3):
            continue
        test(prefix+"moving", abs(k).l)
        q = k/4
        y0 = note(prefix+"y", (2*E-q+root(4*E*E+q*q))/2)
        x0 = note(prefix+"x", y0+q)
        test(prefix+"straddle", min(x0.l, y0.l, -((x0-2*E)*(y0-2*E)).h))
        same(prefix+"return", x0*y0, E*(x0+y0))
        for tag in ("scale", "offset"):
            name = prefix+tag
            forced = note(name+"_rate", gain+amp[tag])
            test(name+"_nonzero", abs(forced).l)
            test(name+"_magnitude", abs(forced).l-5)
            bounds = []
            for drop in range(4):
                ids = [i for i in range(4) if i != drop]
                covector = []
                for i in range(3):
                    j, l = ids[(i+1)%3], ids[(i+2)%3]
                    covector.append(h[j]-h[l] if abs(m[j]) != abs(m[l]) else Interval(0))
                dot = sum((v[j]+amp[tag]*x[j])*p for p, j in zip(covector, ids))
                lower = note(name+"_drop"+str(drop), a*abs(dot)/(2*sum(map(abs,covector))))
                bounds.append(lower)
                trials.append(cost.l-lower.h)
            test(name+"_increase", peak(bounds).l-cost.h)

    for r in range(2):
        same(f"tie{r}", costs[r], costs[4-r])
        same(f"gain{r}", fits[r], fits[4-r])
    test("weak", max(trials))
    lowest = note("minimum", least(costs))
    test("magnitude", min(lowest.l-3, 4-lowest.h))
    test("leader", min(z.l for z in costs[::2])-max(z.h for z in costs[1::2]))
    test("lower", min(lowest.l, regular.l-lowest.h))
    for name, header, records in (("cases", "name lo80 hi80", rows),
                                  ("controls", "name lo80 hi80 passed", tests)):
        assert len(set(row[0] for row in records)) == len(records)
        with (ROOT/(name+".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)
    print("263 misses", [r[0] for r in tests if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
