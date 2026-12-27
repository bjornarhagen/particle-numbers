"""258. Differentiate both the second ray coefficient and the trace projection."""
import csv
from fractions import Fraction as Q
from math import floor, ceil, isqrt, lcm, factorial
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent


def get(name, folder, basename=None):
    p = ROOT/name
    return p if p.exists() else ROOT.parent/folder/(basename or name)


OLD = run_path(str(get("rayrates.py", "250-rayrates")))
Box, Poly = OLD["Box"], OLD["Polynomial"]
UNIT, NOM, R, STOP = [OLD[x] for x in ("GRID", "D", "RADIUS", "END")]
PI = Box(Q("3.14159"), Q("3.14160"))


def read(name, folder, basename=None):
    with get(name, folder, basename).open(newline="") as f:
        yield from csv.DictReader(f)


def boundset(name, origin):
    return {r["name"]: Box(Q(int(r["lo80"]), UNIT), Q(int(r["hi80"]), UNIT))
            for r in read(name, origin, "bounds.csv")}


S = boundset("scalar.csv", "250-rayrates")
G = boundset("gram.csv", "251-gramrate")


def radial():
    ledger = read("steps250.csv", "250-rayrates")
    names = "P D Pc Px Dc Dx Lc Lx Fc Fx".split()
    center = {k: Q(0) for k in names}
    err = center.copy()
    steps = []
    state = (Q(0),)*7
    for j, field, tangent, w, p in OLD["data"]():
        row = next(ledger)
        wm = [OLD["moment"](w, k) for k in range(4)]
        pm = [OLD["moment"](p, k) for k in range(3)]
        state, rate = OLD["advance"](state, field, tangent, wm, pm)
        assert int(row["step"]) == j and rate == Q(row["growth"])
        assert [Q(row[x]) for x in "W0 W1 W2 W3 P0 P1 P2".split()] == wm+pm
        assert list(state) == [Q(int(row[x]), 2**128) for x in "Y d1 d2 d3 Yp q1 q2".split()]
        t = Q(j-1, 16)
        powers = OLD["basis"]((NOM-t)/4)
        a, b = OLD["radial"](w, powers, 0, 5*state[0]+R*wm[1])
        x, y = OLD["radial"](w, powers, 1, state[1]+R*wm[2])
        q, v = OLD["radial"](p, powers, 0, 5*state[4]+R*pm[1])
        exp = OLD["exponential"](t)
        m = Poly([floor(UNIT*exp*(-1)**k/(64**k*factorial(k))) for k in range(17)],
                 UNIT, Q(20, UNIT))

        rr = Poly([17], 16)+(-3)*(a*a)+(-1)*(b*b)
        terms = {"D": Poly([17], 16)+(-1)*(a*a)+(-3)*(b*b), "P": (-2)*(a*b)}
        def primitive(k):
            return terms[k].primitive(center[k], err[k])
        J, U = primitive("P"), primitive("D")
        for suffix, (i, h) in (("c", (q, v)), ("x", (x, y))):
            change = (-6)*(a*i)+(-2)*(b*h)
            terms["P"+suffix] = (-2)*(i*b+a*h)
            terms["D"+suffix] = (-2)*(a*i)+(-6)*(b*h)
            j1, u1 = primitive("P"+suffix), primitive("D"+suffix)
            terms["L"+suffix] = change*J+rr*j1+terms["P"+suffix]*U+terms["P"]*u1
            terms["F"+suffix] = m*(i*U+a*u1+h*J+b*j1)

        for k in names:
            term = terms[k]
            center[k] += term.area(STOP if j == 78 else 1)
            err[k] += term.r/16+(R*term.norm if j == 78 else 0)
            steps.append((j, k, *OLD["bounds"](OLD["interval"](center[k], err[k]))))
    assert next(ledger, None) is None and len(steps) == 780
    return steps, {k: OLD["interval"](center[k], err[k]) for k in names}


def midpoint(z):
    return (z.lo+z.hi)/2


def root(z):
    assert z.lo > 0
    return Box(Q(isqrt(floor(UNIT**2*z.lo)), UNIT),
               Q(1+isqrt(ceil(UNIT**2*z.hi)-1), UNIT))


def gram(note, overlap):
    g, dg, k, dk, n, dn = (S[name] for name in
                            ("G", "Gdot", "kappa", "kappadot", "nu", "nudot"))
    coeff = {
        "B": {"X": -k, "Y": Box(1)},
        "H": {"X": g*k-n, "Y": -g, "U": Box(1)},
        "Bd": {"Xd": -k, "Yd": Box(1), "X": -dk},
        "Hd": {"Xd": g*k-n, "Yd": -g, "Ud": Box(1),
               "X": dg*k+g*dk-dn, "Y": -dg},
    }

    pairs = [(k, k) for k in coeff]+[("H", "Hd"), ("H", "B"), ("Hd", "B"), ("H", "Bd")]
    acc = dict.fromkeys(pairs, Q(0))
    base = lcm(*range(1, 34))
    den = lcm(*(midpoint(z).denominator for r in coeff.values() for z in r.values()))
    right = NOM
    for i, row in enumerate(read("traces.csv", "251-gramrate")):
        left, width = Q(row["left"]), Q(row["width"])
        assert (int(row["i"]), int(row["j"])) == (i, 78-i)
        assert right == left+width and width > 0
        right = left
        raw = {key: list(map(int, row[key].split())) for key in "X Y U Xd Yd Ud".split()}
        assert all(len(r) == 17 for r in raw.values())
        poly = {}
        for k, terms in coeff.items():
            scales = {x: int(den*midpoint(z)) for x, z in terms.items()}
            poly[k] = [sum(s*raw[x][j] for x, s in scales.items()) for j in range(17)]
        for a, b in pairs:
            total = sum(v*w*(base//(1+j+h)) for j, v in enumerate(poly[a])
                        for h, w in enumerate(poly[b]))
            acc[a, b] += width*Q(total, (den*UNIT)**2*base)
    assert right == -NOM and i == 78

    norms, errors = {}, {}
    for k, terms in coeff.items():
        v = note("norm"+k, root(2*PI*acc[k, k]))
        if k == "Bd":
            gap = sum(abs(z).hi*G["eps"+x].hi+(z.hi-midpoint(z))*G["norm"+x].hi
                      for x, z in terms.items())
            errors[k] = note("epsBd", Box(gap)).hi
        else:
            assert (v.lo, v.hi) == (G["norm"+k].lo, G["norm"+k].hi)
            errors[k] = G["eps"+k].hi
        norms[k] = v.hi

    def inner(a, b):
        gap = norms[a]*errors[b]+norms[b]*errors[a]+errors[a]*errors[b]
        return 2*PI*acc[a, b]+Box(-gap, gap)

    for j, right in enumerate(("H", "Hd", "B")):
        overlap("Z"+str(j), note("Z"+str(j), inner("H", right)), G["Z"+str(j)])
    z3 = note("Z3", inner("B", "B"))
    zd = note("Z2dot", note("HdB", inner("Hd", "B"))+note("HBd", inner("H", "Bd")))
    return z3, zd


def main():
    records, checks = [], []
    def note(key, z):
        lo, hi = OLD["bounds"](z)
        records.append((key, lo, hi))
        return Box(Q(lo, UNIT), Q(hi, UNIT))

    def test(key, value, weak=False):
        checks.append((key, floor(value*UNIT), ceil(value*UNIT),
                       int(value >= 0 if weak else value > 0)))

    def overlap(key, x, y):
        test(key, min(x.hi, y.hi)-max(x.lo, y.lo), True)

    trace, vals = radial()
    data = {k: note(k, v) for k, v in vals.items()}
    for name in ("P", "D", "Pc", "Px"):
        assert (data[name].lo, data[name].hi) == (S[name].lo, S[name].hi)

    z3, zd = gram(note, overlap)
    z0, z1, z2 = G["Z0"], G["Z1"], G["Z2"]

    td, T, b1, g, de = [S[x] for x in ("Tdot", "T", "b1", "G", "delta")]
    k, n, d, kd, nd, dd = [S[x] for x in
                           ("kappa", "nu", "d", "kappadot", "nudot", "ddot")]
    P, D, L = S["P"], S["D"], S["L"]
    assert z0.lo > 0 and z2.lo > 0 and z3.lo > 0 and td.hi < 0 and de.lo > 0
    scale = 4*PI/td
    rel = scale*(S["Kdot"]/S["K"]-td/(2*T)-z1/z0)
    def derivative(end, tag):
        def put(x, v):
            return note(x+tag, v)
        Dc = put("Ddot", data["Dc"]+td*(data["Dx"]+end))
        Lc = put("Ldot", data["Lc"]+td*(data["Lx"]+end*P))
        Fc = put("Fdot", data["Fc"]+td*data["Fx"])
        b = put("b2dot", dd*(k*D/2-L/4)+d*((kd*D+k*Dc)/2-Lc/4))
        i = put("i2dot", Fc+(nd*d*D+n*dd*D+n*d*Dc)/2)
        v = put("deltadot", (i-S["Gdot"]*S["b2"]-g*b-de*S["b1dot"])/b1)
        ks = put("scale", scale*(v/de+zd/z2-2*z1/z0))
        ko = put("offset", ks+rel)
        return v, ks, ko

    delta, ks, ko = derivative(Q(17, 16), "")
    omitted, xs, xo = derivative(0, "_omit")
    end = note("endpoint", -17*S["M"]*td/(16*b1))
    shift = note("shift", scale*end/de)
    overlap("endpoint", delta-omitted, end)
    overlap("ordinary", ko-ks, G["sigma"]*G["a"]/G["Lg"])
    test("positive", min(end.lo, (delta-omitted).lo)-2)

    for tag, true, alt, a, b, sign in (("offset", ko, xo, -12, -9, -1),
                                        ("scale", ks, xs, 12, 15, 1)):
        test(tag, min(true.lo-a, b-true.hi))
        test(tag+"_sign", (true*sign).lo)
        test(tag+"_width", Q(1, 10)+true.lo-true.hi)
        overlap(tag+"_shift", true-alt, shift)
        test(tag+"_control", -2-max(shift.hi, (true-alt).hi))
    test("fixed", min(ks.lo, -ko.hi))
    D0 = note("Dstar", z2/z3)
    E = note("Estar", de/(2*D0))
    J = note("Jstar", 1-z2*z2/(z0*z3))
    test("domain", min(J.lo, 1-J.hi, E.lo))
    test("Estar", min(E.lo-Q("1.08"), Q("1.14")-E.hi))
    test("Jstar", min(J.lo-Q(".08"), Q(".11")-J.hi))
    overlap("amplitude", G["a"]/G["Lg"], 8*E*(1-J))

    for name, fields, grid in (("rays", "step name lo80 hi80", trace),
                               ("bounds", "name lo80 hi80", records),
                               ("controls", "name lo80 hi80 passed", checks)):
        with (ROOT/(name+".csv")).open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(grid)
    print("258 misses", [name for name, _, _, ok in checks if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
