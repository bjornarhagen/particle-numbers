"""258. Independently integrate physical ray rates and nominal trace products."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

DIR = Path(__file__).resolve().parent


def find(local, folder="", filename=""):
    p = DIR/local
    if not p.exists():
        p = DIR.parent/folder/(filename or local)
    assert p.is_file(), p
    return p


def load(local, folder="", filename=""):
    csv.field_size_limit(2**20)
    with find(local+".csv", folder, filename).open(newline="") as f:
        return list(csv.DictReader(f))


def endpoints(key, origin):
    return {r["name"]: (F(int(r["lo80"]), S), F(int(r["hi80"]), S))
            for r in load(key, origin, "bounds.csv")}


U = run_path(str(find("replay250.py", "250-rayrates", "check.py")))
add, mul, coef, div, ball = [U[k] for k in ("plus", "times", "scale", "divide", "around")]
S, R, T, Series = [U[k] for k in ("S", "R", "T", "Series")]
PI = F("3.14159"), F("3.14160")
SC = endpoints("scalar", "250-rayrates")
GR = endpoints("gram", "251-gramrate")


def rays(details):
    verify = {(int(r["step"]), r["name"]): r for r in load("rays")}
    assert len(verify) == 780
    led = load("steps250", "250-rayrates")
    inputs = [r for r in load("steps", "156-persist") if r["id"] == "2"]
    linear = [r for r in load("tangent", "189-perturb") if r["input"] == "sin"]
    assert len(led) == 78
    state = dict.fromkeys("Y d1 d2 d3 Yp q1 q2".split(), F(0))
    names = "P D Pc Px Dc Dx Lc Lx Fc Fx".split()
    old = dict.fromkeys(names, (F(0), F(0)))
    w = p = None

    for j, row in enumerate(led, 1):
        r, s = inputs[j-1], linear[j-1]
        assert all(int(v["step"]) == j for v in (r, s, row))
        w = U["read_field"](r, 128, w)
        p = U["read_field"](s, 80, p)
        U["update"](row, state, w, p, r, s)
        start = F(j-1, 16)
        basis = U["rotate"]((T-start)/4)
        a, b, x, y = U["phases"](w, basis, (5*state["Y"], state["d1"]))
        c, d = U["phases"](p, basis, (5*state["Yp"],))
        z = U["exp32"](-start/4)*S
        damp = Series([F((z/((-64)**k*factorial(k)))//1, S)
                       for k in range(17)], F(20, S))
        peak = Series([F(17, 16)], F(0))
        op = peak-3*(a*a)-b*b
        q = peak-a*a-3*(b*b)
        mix = -2*(b*a)
        integrands = {"P": mix, "D": q}
        qm, jm = q.anti(old["D"]), mix.anti(old["P"])
        for tag, left, right in (("x", x, y), ("c", c, d)):
            d1 = -2*(left*a)-6*(right*b)
            d2 = -2*(left*b+right*a)
            d3 = -2*(right*b)-6*(left*a)
            integrands["D"+tag] = d1
            integrands["P"+tag] = d2
            qa = d1.anti(old["D"+tag])
            ja = d2.anti(old["P"+tag])
            integrands["F"+tag] = (qa*a+qm*left+ja*b+jm*right)*damp
            integrands["L"+tag] = ja*op+jm*d3+qa*mix+qm*d2
        for k, poly in integrands.items():
            t = U["STOP"] if j == 78 else 1
            center = old[k][0]+poly.integral(t)
            radius = old[k][1]+poly.err/16+(R*poly.b if j == 78 else 0)
            old[k] = center, radius
            U["compare"](verify.pop((j, k)), ball(center, radius))
        if j%16 == 0 and details:
            print("258 replayed", j, "steps", flush=True)
    assert not verify
    return {k: ball(*v) for k, v in old.items()}


def root(interval):
    lo, hi = interval
    a = isqrt((lo*S*S)//1)
    b = isqrt((hi*S*S)//1)
    return F(a, S), F(b+(b*b < hi*S*S), S)


def gram(take, overlap):
    names = "X Y U Xd Yd Ud".split()
    prod = {(k, z): F(0) for k in names for z in names if k <= z}
    traces = load("traces", "251-gramrate")
    assert len(traces) == 79
    prev = -T
    for idx, rec in enumerate(reversed(traces)):
        width = F(rec["width"])
        assert (int(rec["i"]), int(rec["j"])) == (78-idx, idx)
        assert width > 0 and F(rec["left"]) == prev
        prev += width
        seq = {k: [F(int(x), S) for x in rec[k].split()] for k in names}
        assert all(len(s) == 17 for s in seq.values())
        for k, z in prod:
            terms = U["convolve"](seq[k], seq[z])
            prod[k, z] += width*sum(v/m for m, v in enumerate(terms, 1))
    assert prev == T
    k, g, v, gd, kd, vd = [SC[n] for n in
                           ("kappa", "G", "nu", "Gdot", "kappadot", "nudot")]
    coeff = add(mul(k, g), coef(-1, v))
    delta = add(mul(k, gd), mul(g, kd), coef(-1, vd))
    weights = {
        "B": {"X": coef(-1, k), "Y": ball(1)},
        "H": {"U": ball(1), "X": coeff, "Y": coef(-1, g)},
        "Bd": {"Yd": ball(1), "X": coef(-1, kd), "Xd": coef(-1, k)},
        "Hd": {"Ud": ball(1), "Xd": coeff, "Yd": coef(-1, g),
               "Y": coef(-1, gd), "X": delta}}
    def center(left, right):
        v = sum(sum(x)*sum(y)*prod[min(m, n), max(m, n)]
                for m, x in weights[left].items() for n, y in weights[right].items())
        return coef(v/2, PI)

    norms = {}
    errors = {}
    for q, row in weights.items():
        mag = take("norm"+q, root(center(q, q)))
        norms[q] = mag[1]
        if q == "Bd":
            radius = sum(max(abs(lo), abs(hi))*GR["eps"+x][1]
                         +(hi-lo)*GR["norm"+x][1]/2 for x, (lo, hi) in row.items())
            errors[q] = take("epsBd", ball(radius))[1]
        else:
            assert GR["norm"+q] == mag
            errors[q] = GR["eps"+q][1]

    def evaluate(left, right):
        a, b = norms[left], norms[right]
        eps = (a+errors[left])*(b+errors[right])-a*b
        return add(center(left, right), ball(0, eps))
    for j, label in enumerate(("H", "Hd", "B")):
        name = "Z"+str(j)
        overlap(name, take(name, evaluate("H", label)), GR[name])
    z3 = take("Z3", evaluate("B", "B"))
    a = take("HdB", evaluate("Hd", "B"))
    b = take("HBd", evaluate("H", "Bd"))
    return z3, take("Z2dot", add(a, b))


def verify(details):
    ledger = {r["name"]: r for r in load("bounds")}
    checks = {r["name"]: r for r in load("controls")}
    def take(label, values):
        return U["compare"](ledger.pop(label), values)
    def test(label, margin, closed=False):
        row = checks.pop(label)
        U["compare"](row, ball(margin))
        assert int(row["passed"]) == (margin >= 0 if closed else margin > 0)
    def overlap(label, v, w):
        test(label, min(v[1], w[1])-max(v[0], w[0]), True)

    path = {k: take(k, v) for k, v in rays(details).items()}
    assert all(path[k] == SC[k] for k in ("P", "D", "Pc", "Px"))
    z3, rate = gram(take, overlap)
    z0, z1, z2 = [GR["Z"+str(i)] for i in range(3)]
    assert min(z0[0], z2[0], z3[0]) > 0

    td, k, n, d, c, nu, dd = [SC[key] for key in
                             ("Tdot", "kappa", "nu", "d", "kappadot", "nudot", "ddot")]
    conv = div(coef(4, PI), td)
    shift = mul(conv, add(div(SC["Kdot"], SC["K"]), coef(F(-1, 2), div(td, SC["T"])),
                          coef(-1, div(z1, z0))))
    D = SC["D"]
    compare = []
    for tag, p in (("_omit", F(0)), ("", F(17, 16))):
        def get(name, v):
            return take(name+tag, v)
        dD = get("Ddot", add(path["Dc"], mul(td, add(path["Dx"], ball(p)))))
        dL = get("Ldot", add(path["Lc"], mul(td, add(path["Lx"], coef(p, SC["P"])))))
        dF = get("Fdot", add(path["Fc"], mul(td, path["Fx"])))
        term1 = mul(dd, add(coef(2, mul(k, D)), coef(-1, SC["L"])))
        term2 = mul(d, add(coef(2, add(mul(c, D), mul(k, dD))), coef(-1, dL)))
        b = get("b2dot", coef(F(1, 4), add(term1, term2)))
        a = get("i2dot", add(dF, coef(F(1, 2), add(mul(nu, d, D), mul(n, dd, D),
                                                       mul(n, d, dD)))))
        neg = add(mul(SC["delta"], SC["b1dot"]), mul(SC["G"], b),
                  mul(SC["Gdot"], SC["b2"]))
        dot = get("deltadot", div(add(a, coef(-1, neg)), SC["b1"]))
        rel = add(div(dot, SC["delta"]), div(rate, z2), coef(-2, div(z1, z0)))
        scaled = get("scale", mul(conv, rel))
        absolute = get("offset", add(scaled, shift))
        compare.append((dot, scaled, absolute))

    alt, true = compare
    sub = [add(x, coef(-1, y)) for x, y in zip(true, alt)]
    endpoint = take("endpoint", coef(F(-17, 16), div(mul(SC["M"], td), SC["b1"])))
    diff = take("shift", div(mul(conv, endpoint), SC["delta"]))
    overlap("endpoint", endpoint, sub[0])
    overlap("ordinary", add(true[2], coef(-1, true[1])),
            div(mul(GR["sigma"], GR["a"]), GR["Lg"]))
    test("positive", min(endpoint[0], sub[0][0])-2)
    for tag, i, lo, hi in (("offset", 2, -12, -9), ("scale", 1, 12, 15)):
        a, b = true[i]
        test(tag, min(a-lo, hi-b))
        test(tag+"_sign", -b if i == 2 else a)
        test(tag+"_width", F(1, 10)+a-b)
        overlap(tag+"_shift", sub[i], diff)
        test(tag+"_control", -2-max(sub[i][1], diff[1]))
    test("fixed", min(true[1][0], -true[2][1]))
    Dstar = take("Dstar", div(z2, z3))
    E = take("Estar", coef(F(1, 2), div(SC["delta"], Dstar)))
    loss = div(mul(z2, z2), mul(z0, z3))
    J = take("Jstar", add(ball(1), coef(-1, loss)))
    test("domain", min(J[0], 1-J[1], E[0]))
    test("Jstar", min(J[0]-F(8, 100), F(11, 100)-J[1]))
    test("Estar", min(E[0]-F(108, 100), F(114, 100)-E[1]))
    overlap("amplitude", div(GR["a"], GR["Lg"]), coef(8, mul(E, add(ball(1), coef(-1, J)))))
    assert not ledger and not checks
    print("258 verified 780 cumulative bounds and 79 trace pieces")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
