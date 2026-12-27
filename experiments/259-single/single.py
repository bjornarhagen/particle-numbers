"""259. Test signed lattice gaps for each unknown calibration."""
import csv
from fractions import Fraction as F
from math import floor, ceil, comb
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


def run():
    raw = {r["item"]: Interval(r["lower"], r["upper"]) for r in
           read_csv("scales", "232-subsequences")+read_csv("angles", "236-ordinal")}
    amps = {r["name"]: Interval(F(int(r["lo80"]), S), F(int(r["hi80"]), S))
            for r in read_csv("amplitude", "258-amplitude", "bounds")}
    rows, results = [], []

    def note(name, value):
        if not isinstance(value, Interval):
            value = Interval(value)
        left, right = floor(value.l*S), ceil(value.h*S)
        rows.append((name, left, right))
        return Interval(F(left, S), F(right, S))

    def test(name, val, weak=False):
        results.append((name, floor(val*S), ceil(val*S), int(val >= 0 if weak else val > 0)))

    def zero(name, value):
        enclosure = note(name, value)
        test(name, min(enclosure.h, -enclosure.l), True)

    def distance(name, z):
        integer = floor(z.midpoint())
        note(name+"_floor", integer)
        # Positive only if strictly between these two consecutive integers.
        return note(name+"_gap", Interval(min(z.l-integer, integer+1-z.h),
                                          min(z.h-integer, integer+1-z.l, F(1, 2))))

    pi = Interval("3.14159", "3.14160")
    angle = note("lambda", raw["lambda"])
    beta = note("beta", raw["beta"])
    E, J = amps["Estar"], amps["Jstar"]
    test("domain", min(angle.l-F(".387"), F(".388")-angle.h, E.l-F(1, 2), J.l, 1-J.h))
    for i in range(1, 5):
        test(f"separation_{i}", distance(f"separation_{i}", i*angle).l-F(1, 10))
    for i in range(4):
        test(f"example_{i}", distance(f"example_{i}", i*angle+F(1, 10)).l-F(1, 50))
    s, c = raw["sine"], raw["cosine"]
    t, h = {}, {}
    for m in range(1, 4):
        a = [comb(m, j)*c**(m-j)*s**j*(-1)**(j//2) for j in range(m+1)]
        t[m] = note(f"cot_{m}", sum(a[::2])/sum(a[1::2]))
        t[-m] = -t[m]
        h[-m] = h[m] = 1+t[m]*t[m]

    for r in range(4):
        tag = "triple_"+str(r)
        m = [i-r for i in range(4) if i != r]
        w = [h[m[(j+1)%3]]-h[m[(j+2)%3]] for j in range(3)]
        den = note(tag+"_den", sum(v*t[j] for v, j in zip(w, m)))
        test(tag+"_valid", abs(den).l)
        top = sum(v*j*h[j] for v, j in zip(w, m))
        critical = note(tag+"_critical", pi*top/den)
        for mode in ("offset", "scale"):
            gap = abs(critical-amps[mode])
            test(tag+"_"+mode, gap.l)
            test(tag+"_"+mode+"_margin", gap.l-1)

    harmonics = {}
    for mode, u, v in (("offset", 4, 6), ("scale", 2, 4)):
        eta = 4*(-beta+E*(2-3*J))
        if mode == "scale":
            eta -= 4*E*(1-J)
        note(mode+"_eta", eta)
        for m in range(3):
            key = f"{mode}_{m}"
            val = note(key+"_cancelled", 4*E*(u-v*J-m))
            zsum = m*(E-beta)+(2-m)*(-beta)
            zero(key+"_beta", 2*eta-4*zsum-val)
            harmonics[mode, m] = val

    margins, artificial = [], []
    for r in range(2):
        other = 3-r
        i, j = [x for x in range(4) if x not in (r, other)]
        x, y = t[i-r], t[j-r]
        den = x-y
        test(f"sign_{r}", den.l)
        rate = note(f"rate_{r}", pi*((r-i)*h[i-r]+(j-r)*h[j-r])/den)
        for mode in ("offset", "scale"):
            key = f"{mode}_{r}{other}"
            slope = amps[mode]
            omega = note(key+"_omega", slope+rate)
            test(key+"_nonzero", abs(omega).l)
            test(key+"_magnitude", abs(omega).l-2)

            for m in range(3):
                label = key+f"_{m}"
                rhs = note(label+"_rhs", -(x+y)*(Interval(j-i)/den+harmonics[mode, m]))
                required = note(label+"_h", rhs/omega)
                shifted = note(label+"_shift", required-(other-r)*angle)
                gap = distance(label, shifted)
                margins.append(gap)
                test(label+"_exclude", gap.l)
                test(label+"_strength", gap.l-F(".01"))
                k = floor(shifted.midpoint()+F(1, 2))
                note(label+"_nearest", k)
                target = k+(other-r)*angle
                hypothetical = note(label+"_altered", rhs/target-rate)
                zero(label+"_fit", target*(hypothetical+rate)-rhs)
                artificial.append(note(label+"_change", abs(hypothetical-slope)))
    assert len(margins) == len(artificial) == 12
    test("near_lattice", F(1, 10)-min(g.h for g in margins))
    test("near_slope", F(1, 2)-min(g.h for g in artificial))
    for file, header, data in (("constants", "name lo80 hi80", rows),
                               ("controls", "name lo80 hi80 passed", results)):
        assert len(set(v[0] for v in data)) == len(data)
        with (ROOT/(file+".csv")).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(header.split())
            out.writerows(data)
    print("259 misses", [r[0] for r in results if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
