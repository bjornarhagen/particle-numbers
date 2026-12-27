"""266. Collect shared trace errors before testing the lattice gap."""
import csv
from fractions import Fraction as F
from math import floor, ceil, isqrt, lcm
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

    def midpoint(self):
        return (self.l+self.h)/2



def root(x):
    assert x.l > 0
    return Interval(F(isqrt(floor(x.l*S*S)), S), F(1+isqrt(ceil(x.h*S*S)-1), S))


def load(name, source, stem="bounds"):
    return {r["name"]: Interval(F(int(r["lo80"]), S), F(int(r["hi80"]), S))
            for r in read_csv(name, source, stem)}



NOM = F(round(F("4.8707084490933115")*2**40), 2**40)
KEYS = "X Y U Xd Yd Ud".split()


def trace_products():
    # Integrate 21 products once, then take all row combinations.
    G = [[F(0)]*6 for _ in KEYS]
    D = lcm(*range(1, 34))
    right = NOM
    for i, row in enumerate(read_csv("traces", "251-gramrate", "traces")):
        assert (int(row["i"]), int(row["j"])) == (i, 78-i)
        width, left = F(row["width"]), F(row["left"])
        assert right == left+width and width > 0
        right = left
        v = [list(map(int, row[k].split())) for k in KEYS]
        assert all(len(x) == 17 for x in v)
        for j, x in enumerate(v):
            moment = [sum(c*(D//(1+b+p)) for b, c in enumerate(x)) for p in range(17)]
            for k in range(j+1):
                G[j][k] += width*F(sum(y*z for y,z in zip(moment, v[k])), D*S*S)
    assert i == 78 and right == -NOM
    return [[G[max(i,j)][min(i,j)] for j in range(6)] for i in range(6)]


def run():
    scalar = load("scalar", "250-rayrates")
    gram = load("gram", "251-gramrate")
    amp = load("amplitude", "258-amplitude")
    phase = load("lattice", "259-single", "constants")
    pi = Interval("3.14159", "3.14160")
    rows, tests = [], []
    def note(name, x):
        lo, hi = floor(S*x.l), ceil(S*x.h)
        rows.append((name, lo, hi))
        return Interval(F(lo, S), F(hi, S))

    def test(name, v, weak=False):
        tests.append((name, floor(S*v), ceil(S*v), int(v >= 0 if weak else v > 0)))

    def same(name, x, y):
        test(name, min(x.h, y.h)-max(x.l, y.l), True)


    def common(name, *values):
        lo, hi = max(x.l for x in values), min(x.h for x in values)
        test(name+"_overlap", hi-lo, True)
        return note(name, Interval(lo, hi))

    mat = trace_products()
    def ip(a, b):
        return (2*pi)*sum(c*d*mat[i][j] for i,c in enumerate(a)
                          for j,d in enumerate(b))
    def norm(tag, a):
        return note("norm"+tag, root(ip(a, a))).h

    g, dg, k, dk, n, dn = [scalar[s] for s in
                           ("G", "Gdot", "kappa", "kappadot", "nu", "nudot")]
    O, I = Interval(0), Interval(1)
    coeff = {
        "B": (-k,I,O,O,O,O),
        "H": (g*k-n,-g,I,O,O,O),
        "Bd": (-dk,O,O,-k,I,O),
        "Hd": (dg*k+g*dk-dn,-dg,O,g*k-n,-g,I),
    }
    q = F(11, 12)
    a = {key: tuple(x.midpoint() for x in v) for key,v in coeff.items()}
    C = a["C"] = tuple(b-q*h for b,h in zip(a["B"], a["H"]))
    sizes, errs, radii = {}, {}, {}

    for i, key in enumerate(KEYS):
        a[key] = tuple(int(j == i) for j in range(6))
    for key, v in a.items():
        size = root(ip(v,v))
        sizes[key] = note("norm"+key, size).h
        if key != "C":
            old = amp if key == "Bd" else gram
            assert (size.l, size.h) == (old["norm"+key].l, old["norm"+key].h)
            errs[key] = old["eps"+key].h
    errs["C"] = errs["B"]+q*errs["H"]
    for key, v in coeff.items():
        radii[key] = sum((x.h-x.l)*(sizes[r]+errs[r])/2 for x,r in zip(v,KEYS))
        note("radius"+key, Interval(radii[key]))
    radii["C"] = radii["B"]+q*radii["H"]

    pairs = [("Hd","C"), ("Bd","H")]
    nominal = note("nominal", sum(ip(a[x],a[y]) for x,y in pairs))
    quadratic = sum(errs[x]*errs[y] for x,y in pairs)
    def linear(weights):
        return sum(weights[x]*sizes[y]+weights[y]*sizes[x] for x,y in pairs)
    group = linear(errs)+quadratic
    shared = linear(radii)+quadratic
    for i, key in enumerate(KEYS):
        v = [sum(a[x][i]*a[y][j]+a[y][i]*a[x][j] for x,y in pairs) for j in range(6)]
        shared += errs[key]*norm("F"+key, v)
    note("quadratic", Interval(quadratic))
    test("reduction", F(9,10)*group-shared)

    z0, z1, z2 = [gram["Z"+str(j)] for j in range(3)]
    base = amp["deltadot"]/scalar["delta"] + scalar["Kdot"]/scalar["K"] \
        - scalar["Tdot"]/(2*scalar["T"])
    factor = 4*pi/scalar["Tdot"]
    zd = amp["Z2dot"]
    slopes = {"original": amp["offset"],
              "plain": note("plain", factor*(base+zd/z2-3*z1/z0))}
    same("q_zero", slopes["plain"], slopes["original"])
    for key, e in (("group",group), ("shared",shared)):
        note(key+"_error", Interval(e))
        P = note(key+"_P", nominal+Interval(-e,e))
        same(key+"_identity", P, zd-q*z1)
        slopes[key] = note(key, factor*(base+(P+(q-3*z2/z0)*z1)/z2))
    slopes["combined"] = common("combined", slopes["group"], slopes["shared"], slopes["original"])

    target = "offset_12_0_"
    rhs, fake = phase[target+"rhs"], phase[target+"altered"]
    h = 2+phase["lambda"]
    for key, slope in slopes.items():
        omega = note(key+"_omega", slope+phase["rate_1"])
        d = note(key+"_d", rhs/omega-h)
        J = note(key+"_J", rhs-h*omega)
        same(key+"_product", J, omega*d)
        test(key+"_omega", omega.l)
        if key in ("original","plain"):
            test(key+"_unresolved", min(-d.l, d.h), True)
        else:
            test(key+"_signed", min(d.l, F(".01")-d.h, J.l, fake.l-slope.h))
        if key == "shared":
            test("precision", min(d.l-F(".0005"), F(".006")-d.h))

    # Even if the interval hits the integer, zero is a valid distance floor.
    assert key == "combined"
    price_a = gram["a"]
    t = {i: phase[f"cot_{i}"] for i in range(1, 4)}
    t.update({-i: -z for i,z in t.items()})
    s2 = Interval(1)/(1+t[1]*t[1])
    c = t[1]*root(s2)
    rivals = [note("four", price_a*pi*s2/(1-2*c*c+c))]
    for r in range(4):
        labels = [j-r for j in range(4) if j != r]
        w = []
        for j in range(3):
            y,z = labels[(j+1)%3], labels[(j+2)%3]
            w.append(abs(t[y]*t[y]-t[z]*t[z]) if abs(y) != abs(z) else O)
        den = phase[f"triple_{r}_den"]
        critical = phase[f"triple_{r}_critical"]
        rivals.append(note("S"+str(r), price_a*abs(den*(amp["offset"]-critical))/(2*sum(w))))

    for r,s,i,j in [(0,3,1,2), (1,2,0,3)]:
        tag = f"offset_{r}{s}_"
        coeff = price_a*abs(t[i-r]-t[j-r])/4
        for m in range(3):
            if (r,m) == (1,0):
                assert abs(d).h < F(1,2)
                p = note("D120_shift", coeff*abs(omega)*abs(d))
                v = note("D120_signed", coeff*abs(J))
                corrected = common("D120", p, v)
            else:
                gap = phase[tag+str(m)+"_gap"]
                assert gap.l > 0
                rivals.append(note(f"D{r}{s}{m}", coeff*abs(phase[tag+"omega"])*gap))
    assert len(rivals) == 10
    other = min(x.l for x in rivals)
    test("magnitude", min(corrected.l-F(".005"), F(".04")-corrected.h))
    test("winner", other-corrected.h)
    test("factor", other-3*corrected.h)

    for name, header, records in (("bounds", "name lo80 hi80", rows),
                                  ("controls", "name lo80 hi80 passed", tests)):
        assert len(set(row[0] for row in records)) == len(records)
        with (ROOT/(name+".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)
    print("266 misses", [r[0] for r in tests if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
