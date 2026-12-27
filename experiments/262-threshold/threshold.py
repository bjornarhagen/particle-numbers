"""262. Critical error for one missing calibration."""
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
    M = note("M", (1-2*c*c+c)/(s*c))
    four = note("four", a*pi*s/(c*M))
    test("four", four.l-6)

    for q in (-1, 1):
        name = "profile_"+str(q)
        y = note(name+"_y", (2*E-q+root(4*E*E+q*q))/2)
        x = note(name+"_x", y+q)
        test(name+"_positive", min(x.l, y.l))
        same(name+"_identity", x*y, E*(x+y))
        test(name+"_sides", -((x-2*E)*(y-2*E)).h)
        u, v = 2*E+q, 2*E
        test(name+"_false", min(u.l, v.l, abs(u*v-E*(u+v)).l))

    t = {i: phase[f"cot_{i}"] for i in range(1, 4)}
    t.update({-i: -z for i, z in t.items()})
    h = {i: 1+z*z for i, z in t.items()}
    for mode in ("offset", "scale"):
        slope = amp[mode]
        prices = {}
        for r in range(4):
            title = "S"+str(r)
            label = mode+"_"+title
            m = [j-r for j in range(4) if j != r]
            v = [slope*t[i]-pi*i*h[i] for i in m]
            w = []
            for j in range(3):
                b, d = m[(j+1)%3], m[(j+2)%3]
                z = h[b]-h[d] if abs(b) != abs(d) else Interval(0)
                assert z.l*z.h > 0 or z.l == z.h == 0
                w.append(z)
            signed = note(label+"_signed", sum(x*y for x, y in zip(w, v))/sum(map(abs, w)))
            price = note(label, a*abs(signed)/2)
            prices[title] = price
            # Fit a constant and h to the desired signed residual.
            target = [signed*(1 if z.l > 0 else -1 if z.h < 0 else 0) for z in w]
            u = [x-y for x, y in zip(v, target)]

            i, j = max(((0, 1), (0, 2), (1, 2)),
                       key=lambda b: abs(h[m[b[0]]].midpoint()-h[m[b[1]]].midpoint()))
            note(label+"_pair", Interval(10*i+j))
            tilt = note(label+"_tilt", (u[i]-u[j])/(h[m[i]]-h[m[j]]))
            zero = note(label+"_intercept", u[i]-tilt*h[m[i]])
            actual = [x-zero-tilt*h[l] for l, x in zip(m, v)]
            for k in range(3):
                same(label+"_fit"+str(k), actual[k], target[k])
            fit = note(label+"_fit", a*peak(list(map(abs, actual)))/2)
            same(label+"_dual", price, fit)
        for i in range(2):
            same(mode+f"_mirror{i}", prices[f"S{i}"], prices[f"S{3-i}"])

        for r, s0, i, j in ((0, 3, 1, 2), (1, 2, 0, 3)):
            base = mode+f"_{r}{s0}"
            factor = a*abs((t[i-r]-t[j-r])*phase[base+"_omega"])/4
            for m in range(3):
                title = f"D{r}{s0}{m}"
                key = base+f"_{m}"
                z, floor_k, gap = [phase[key+"_"+name] for name in ("shift", "floor", "gap")]
                k = floor(z.midpoint())
                assert floor_k.l == floor_k.h == k
                assert gap.l == min(z.l-k, k+1-z.h)
                assert gap.h == min(z.h-k, k+1-z.l, F(1, 2))
                # Keep the failed 259 prerequisite visible. The signed margin
                # can straddle zero, while an actual distance is nonnegative.
                test(key+"_positive_gap", gap.l)
                gap = Interval(max(F(0), gap.l), gap.h)
                prices[title] = note(mode+"_"+title, factor*gap)

        best = []
        for count in range(3):
            choice = {k: z for k, z in prices.items() if k[0] == "S" or int(k[-1]) >= 2-count}
            tag = mode+"_allow"+str(count)
            win = note(tag, least(list(choice.values())))
            best.append(win)
            test(tag+"_four", four.l-win.h)
            test(tag+"_positive", win.l)

            targets = (("D032",), (), ("D120",)) if mode == "offset" else (
                ("S1", "S2"), ("D031",), ("D031",))
            expected = targets[count]
            if expected:
                test(tag+"_leader", min(z.l for k, z in choice.items() if k not in expected)
                     -max(choice[k].h for k in expected))
        test(mode+"_reduction", best[0].l-best[2].h)
        if mode == "offset":
            test("offset_limit", 1-best[0].h)
            test("offset_open", F(2, 5)-best[2].h)
            test("offset_one", best[1].l-best[2].h)
        else:
            test("scale_limit", min(best[0].l-1, 3-best[0].h))
            test("scale_open", 1-best[2].h)
            test("scale_one", min(prices["D030"].l, prices["D120"].l)-best[1].h)

    for name, header, records in (("cases", "name lo80 hi80", rows),
                                  ("controls", "name lo80 hi80 passed", tests)):
        assert len(set(row[0] for row in records)) == len(records)
        with (ROOT/(name+".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)
    print("262 misses", [r[0] for r in tests if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
