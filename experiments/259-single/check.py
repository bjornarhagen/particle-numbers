"""259. Verify four-view exclusions via rational sine and cosine polynomials."""
import argparse
import csv
from fractions import Fraction as Q
from math import floor, ceil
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


def trig(s, c):
    # Expand homogeneous polynomials by multiplying successively by c+i s.
    # The column index is the exponent of s.
    x, y = [1], [0]
    for m in range(1, 4):
        x, y = ([a-b for a, b in zip(x+[0], [0]+y)],
                [a+b for a, b in zip(y+[0], [0]+x)])
        def evaluate(coeff):
            return add(*(scale(z, (s[0]**j*c[0]**(m-j), s[1]**j*c[1]**(m-j)))
                         for j, z in enumerate(coeff)))
        yield ratio(evaluate(x), evaluate(y))


def review(details):
    records, tests = value("constants"), value("controls")
    def match(rec, z):
        assert int(rec["lo80"]) == floor(S*z[0]), rec["name"]
        assert int(rec["hi80"]) == ceil(S*z[1]), rec["name"]
        return unpack(rec)
    def take(key, z):
        return match(records.pop(key), z)
    def test(key, d, inclusive=False):
        r = tests.pop(key)
        match(r, point(d))
        assert int(r["passed"]) == (d >= 0 if inclusive else d > 0)
    def contains(key, delta):
        lo, hi = take(key, delta)
        test(key, min(-lo, hi), True)
    def gap(name, z):
        a = floor((z[0]+z[1])/2)
        take(name+"_floor", point(a))
        return take(name+"_gap", minus(point("1/2"),
                    absolute(minus(z, point(Q(2*a+1, 2))))))
    values = {r["item"]: (Q(r["lower"]), Q(r["upper"])) for r in
              source("scales", "232-subsequences")+source("angles", "236-ordinal")}
    claim = {r["name"]: unpack(r) for r in source("amplitude", "258-amplitude", "bounds")}
    lam = take("lambda", values["lambda"])
    E, J = claim["Estar"], claim["Jstar"]
    beta = take("beta", values["beta"])
    test("domain", min(lam[0]-Q(".387"), Q(".388")-lam[1], E[0]-Q("1/2"), J[0], 1-J[1]))
    for n in range(4):
        a, b = "separation_"+str(n+1), "example_"+str(n)
        test(a, gap(a, scale(n+1, lam))[0]-Q(1, 10))
        test(b, gap(b, add(point(".1"), scale(n, lam)))[0]-Q(1, 50))
    pi = Q("3.14159"), Q("3.14160")
    cot, h = {}, {}
    for k, z in enumerate(trig(values["sine"], values["cosine"]), 1):
        cot[k] = take("cot_"+str(k), z)
        cot[-k] = scale(-1, cot[k])
        h[k] = h[-k] = add(point(1), times(cot[k], cot[k]))

    for r in range(4):
        tag = "triple_"+str(r)
        a, b, c = (v-r for v in range(4) if v != r)
        def det(row):
            return add(times(row[a], minus(h[b], h[c])),
                       times(row[b], minus(h[c], h[a])),
                       times(row[c], minus(h[a], h[b])))
        base = take(tag+"_den", det(cot))
        test(tag+"_valid", absolute(base)[0])
        target = take(tag+"_critical",
                      ratio(times(pi, det({j: scale(j, h[j]) for j in (a,b,c)})), base))
        for kind in ("scale", "offset"):
            lo = absolute(minus(claim[kind], target))[0]
            test(tag+"_"+kind, lo)
            test(tag+"_"+kind+"_margin", lo-1)

    gap_bounds, changes, rates = [], [], {}
    for kind in ("scale", "offset"):
        eta = scale(4, minus(times(E, minus(point(2), scale(3, J))), beta))
        slope = claim[kind]
        u = 4 if kind == "offset" else 2
        if kind == "scale":
            eta = minus(eta, scale(4, times(E, minus(point(1), J))))
        take(kind+"_eta", eta)
        cancelled = []
        for m in range(3):
            stem = kind+"_"+str(m)
            term = times(scale(4, E), minus(point(u-m), scale(u+2, J)))
            collected = take(stem+"_cancelled", term)
            cancelled.append(collected)
            nodes = [minus(E,beta)]*m+[scale(-1,beta)]*(2-m)
            contains(stem+"_beta", minus(minus(scale(2,eta), scale(4,add(*nodes))), collected))

        for r, s, i, j in [(0,3,1,2), (1,2,0,3)]:
            x, y = cot[i-r], cot[j-r]
            den = minus(x, y)
            num = minus(scale(j-r, h[j-r]), scale(i-r, h[i-r]))
            if r not in rates:
                test(f"sign_{r}", den[0])
                rates[r] = take(f"rate_{r}", times(pi, ratio(num, den)))
            rate = rates[r]
            prefix = kind+f"_{r}{s}"
            omega = take(prefix+"_omega", add(rate, slope))
            test(prefix+"_nonzero", absolute(omega)[0])
            test(prefix+"_magnitude", absolute(omega)[0]-2)
            for m, z in enumerate(cancelled):
                name = prefix+"_"+str(m)
                rhs = take(name+"_rhs", times(scale(-1, add(x,y)),
                                               add(z, ratio(point(j-i), den))))
                required = take(name+"_h", ratio(rhs, omega))
                move = scale(s-r, lam)
                shift = take(name+"_shift", minus(required, move))
                g = gap(name, shift)
                gap_bounds.append(g)
                test(name+"_exclude", g[0])
                test(name+"_strength", g[0]-Q(1,100))
                nearest = take(name+"_nearest", point((sum(shift)+1)//2))
                desired = add(nearest, move)
                fake = take(name+"_altered", minus(ratio(rhs, desired), rate))
                contains(name+"_fit", minus(times(add(fake, rate), desired), rhs))
                changes.append(take(name+"_change", absolute(minus(slope, fake))))
                if details:
                    print("259", name, "shifted", shift, "distance", g, flush=True)
    test("near_lattice", Q(1,10)-min(r[1] for r in gap_bounds))
    test("near_slope", Q(1,2)-min(r[1] for r in changes))
    assert not records and not tests
    print("259 checked", len(gap_bounds), "integer exclusions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    review(cli.parse_args().details)
