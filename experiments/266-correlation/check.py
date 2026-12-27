"""266. Independent replay by forming the nominal polynomials directly."""
import argparse
import csv
from fractions import Fraction as Q
from math import floor, ceil, isqrt, lcm
from pathlib import Path

S = 2**80
HERE = Path(__file__).resolve().parent


def source(name, folder="", alt="constants"):
    path = HERE/(name+".csv")
    if not path.is_file():
        path = HERE.parent/folder/(alt+".csv")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def value(name):
    out = {}
    for r in source(name):
        assert r["name"] not in out
        out[r["name"]] = r
    return out


def unpack(r):
    return Q(int(r["lo80"]), S), Q(int(r["hi80"]), S)


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def times(*pairs):
    a, b = Q(1), Q(1)
    for u, v in pairs:
        nums = a*u, a*v, b*u, b*v
        a, b = min(nums), max(nums)
    return a, b


def scale(k, interval):
    a, b = [k*z for z in interval]
    return min(a, b), max(a, b)


def point(x):
    return Q(x), Q(x)


def minus(a, b):
    return a[0]-b[1], a[1]-b[0]


def ratio(a, b):
    assert b[0]*b[1] > 0
    y = [c/d for c in a for d in b]
    return min(y), max(y)


def absolute(z):
    return max(0, z[0], -z[1]), max(-z[0], z[1])



def root(x):
    lo = isqrt(floor(x[0]*S*S))
    hi = isqrt(floor(x[1]*S*S))
    return Q(lo,S), Q(hi+(hi*hi < x[1]*S*S), S)


def verify(details):
    recorded, tests = value("bounds"), value("controls")
    def match(row, vals):
        assert int(row["lo80"]) == floor(S*vals[0]), row["name"]
        assert int(row["hi80"]) == ceil(S*vals[1]), row["name"]
        return unpack(row)
    def take(k, vals):
        return match(recorded.pop(k), vals)
    def test(k, margin, closed=False):
        r = tests.pop(k)
        match(r, point(margin))
        assert int(r["passed"]) == (margin >= 0 if closed else margin > 0)
    def agree(name, x, y):
        test(name, min(x[1], y[1])-max(x[0], y[0]), True)

    def load(name, folder, tag="bounds"):
        return {r["name"]: unpack(r) for r in source(name, folder, tag)}

    scalar = load("scalar", "250-rayrates")
    G = load("gram", "251-gramrate")
    A = load("amplitude", "258-amplitude")
    L = load("lattice", "259-single", "constants")
    pi = Q("3.14159"), Q("3.14160")
    q = Q(11,12)
    k, g, n = (scalar[x] for x in ["kappa","G","nu"])
    dk, dg, dn = (scalar[x] for x in ["kappadot","Gdot","nudot"])
    r = minus(times(k,g), n)
    dr = minus(add(times(k,dg), times(dk,g)), dn)
    basis = ["X","Y","U","Xd","Yd","Ud"]
    forms = {"H":{"U":point(1), "X":r, "Y":scale(-1,g)},
             "B":{"Y":point(1), "X":scale(-1,k)},
             "Hd":{"Ud":point(1), "Xd":r, "Yd":scale(-1,g), "Y":scale(-1,dg), "X":dr},
             "Bd":{"Yd":point(1), "Xd":scale(-1,k), "X":scale(-1,dk)}}
    # Nominal weights in each integrated polynomial. Expand F_i separately.
    mid = {s:{t:sum(f.get(t,point(0)))/2 for t in basis} for s,f in forms.items()}
    mid["C"] = {t:mid["B"][t]-q*mid["H"][t] for t in basis}
    for t in basis:
        mid[t] = {t:Q(1)}
        mid["F"+t] = {
            u:mid["H"][u]*mid["Bd"][t]+mid["H"][t]*mid["Bd"][u]
            +mid["Hd"][u]*mid["C"][t]+mid["Hd"][t]*mid["C"][u]
            for u in basis}

    denom = lcm(*(x.denominator for v in mid.values() for x in v.values()))
    powers = lcm(*range(1,34))
    terms = {s:[(t,int(denom*x)) for t,x in row.items() if x] for s,row in mid.items()}
    totals = {(s,s):Q(0) for s in mid}
    totals["C","Hd"] = totals["H","Bd"] = Q(0)
    traces = source("traces","251-gramrate","traces")
    endpoint = Q(round(Q("4.8707084490933115")*2**40),2**40)
    start = -endpoint
    assert len(traces) == 79

    for j,row in enumerate(reversed(traces)):
        width = Q(row["width"])
        assert int(row["i"]) == 78-j and int(row["j"]) == j
        assert Q(row["left"]) == start and width > 0
        start += width
        raw = {t:list(map(int,row[t].split())) for t in basis}
        assert all(len(v)==17 for v in raw.values())
        p = {s:[sum(mult*raw[k][i] for k,mult in v) for i in range(17)]
             for s,v in terms.items()}
        for s,t in totals:
            coef = [0]*33
            for l,x in enumerate(p[s]):
                for h,y in enumerate(p[t]):
                    coef[l+h] += x*y
            integral = sum(x*(powers//(m+1)) for m,x in enumerate(coef))
            totals[s,t] += width*Q(integral,powers*(denom*S)**2)
    assert start == endpoint
    products = {k:scale(2*v,pi) for k,v in totals.items()}
    norms = {}
    err = {}
    for name in mid:
        norms[name] = take("norm"+name,root(products[name,name]))[1]
        if name.startswith("F") or name == "C":
            continue
        inputs = A if name == "Bd" else G
        assert root(products[name,name]) == inputs["norm"+name]
        err[name] = inputs["eps"+name][1]
    err["C"] = err["B"]+q*err["H"]
    om = {}
    for s,row in forms.items():
        drift = sum((b-a)*(norms[m]+err[m])/2 for m,(a,b) in row.items())
        take("radius"+s,point(drift))
        om[s] = drift
    om["C"] = om["B"]+q*om["H"]
    nominal = take("nominal", add(products["C","Hd"], products["H","Bd"]))
    quad = err["H"]*err["Bd"]+err["C"]*err["Hd"]
    take("quadratic",point(quad))
    group = ((norms["H"]+err["H"])*(norms["Bd"]+err["Bd"])-norms["H"]*norms["Bd"]
             +(norms["C"]+err["C"])*(norms["Hd"]+err["Hd"])-norms["C"]*norms["Hd"])
    shared = (sum(norms["F"+k]*err[k] for k in basis)+quad
              +om["C"]*norms["Hd"]+om["Hd"]*norms["C"]
              +om["H"]*norms["Bd"]+om["Bd"]*norms["H"])
    test("reduction",9*group/10-shared)

    def intersection(name,*vals):
        l,h = max(u for u,_ in vals), min(v for _,v in vals)
        test(name+"_overlap",h-l,True)
        return take(name,(l,h))

    z0,z1,z2 = (G[k] for k in ("Z0","Z1","Z2"))
    zd = A["Z2dot"]
    scalar_term = add(ratio(scalar["Kdot"],scalar["K"]),
                      scale(Q(-1,2),ratio(scalar["Tdot"],scalar["T"])),
                      ratio(A["deltadot"], scalar["delta"]))
    conv = ratio(scale(4,pi),scalar["Tdot"])
    z = scale(-3,ratio(z1,z0))
    direct = times(conv,add(scalar_term,ratio(zd,z2),z))
    slopes = {"plain":take("plain",direct),"original":A["offset"]}
    agree("q_zero",slopes["plain"],slopes["original"])
    coeff = minus(point(q),scale(3,ratio(z2,z0)))
    for label,v in [("shared",shared),("group",group)]:
        take(label+"_error",point(v))
        P = take(label+"_P",add(nominal,(-v,v)))
        agree(label+"_identity",minus(zd,scale(q,z1)),P)
        residual = ratio(add(P,times(coeff,z1)),z2)
        slopes[label] = take(label,times(conv,add(residual,scalar_term)))
    slopes["combined"] = intersection("combined",A["offset"],slopes["shared"],slopes["group"])
    target = add(point(2),L["lambda"])
    R = L["offset_12_0_rhs"]
    for label in ("plain","original","shared","group","combined"):
        deriv = slopes[label]
        omega = take(label+"_omega",add(L["rate_1"],deriv))
        test(label+"_omega",omega[0])
        J = take(label+"_J",minus(R,times(omega,target)))
        d = take(label+"_d",minus(ratio(R,omega),target))
        agree(label+"_product",times(d,omega),J)
        if label in {"plain","original"}:
            test(label+"_unresolved",min(-d[0],d[1]),True)
        else:
            test(label+"_signed",min(d[0],Q(1,100)-d[1],J[0],L["offset_12_0_altered"][0]-deriv[1]))
        if label == "shared":
            test("precision",min(d[0]-Q(1,2000),Q(3,500)-d[1]))

    a = G["a"]
    def cot(i):
        return scale(1 if i>0 else -1, L[f"cot_{abs(i)}"])
    s2 = ratio(point(1),add(point(1),times(cot(1),cot(1))))
    c = times(cot(1),root(s2))
    b4 = ratio(times(pi,a,s2),minus(add(point(1),c),scale(2,times(c,c))))
    others = [take("four",b4)]
    for r in range(4):
        labels = [i-r for i in range(4) if i != r]
        den = L[f"triple_{r}_den"]
        change = absolute(minus(L[f"triple_{r}_critical"],A["offset"]))
        v = [times(cot(j),cot(j)) for j in labels]
        norm = add(*(absolute(minus(v[i],v[j])) for i,j in [(0,1),(0,2),(1,2)]
                     if abs(labels[i]) != abs(labels[j])))
        others.append(take("S"+str(r),ratio(times(a,absolute(den),change),scale(2,norm))))
    for pair,offsets in [("12",(-1,2)),("03",(1,2))]:
        beta = scale(Q(1,4), times(absolute(minus(*map(cot,offsets))),a))
        for m in (2,1,0):
            key = "D"+pair+str(m)
            if key != "D120":
                base = "offset_"+pair+"_"
                gap = L[base+str(m)+"_gap"]
                assert gap[0] > 0
                others.append(take(key,times(beta,gap,absolute(L[base+"omega"]))))
            else:
                assert absolute(d)[1] < Q(1,2)
                corrected = intersection(key,take(key+"_signed",times(beta,absolute(J))),
                                         take(key+"_shift",times(beta,absolute(times(d,omega)))))
    test("magnitude", min(corrected[0]-Q(1,200),Q(1,25)-corrected[1]))
    assert len(others) == 10
    test("winner",min(l-corrected[1] for l,h in others))
    test("factor",min(l-3*corrected[1] for l,h in others))
    assert not tests and not recorded
    if details:
        print("266 checked 79 polynomials, 6 raw errors, 10 alternatives")
    print("266 verified shared error and signed integer tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
