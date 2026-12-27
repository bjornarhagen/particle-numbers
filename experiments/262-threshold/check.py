"""262. Replay via interval contrasts and an explicit three-row fit."""
import argparse
import csv
from fractions import Fraction as Q
from math import floor, ceil, isqrt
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
    recorded, tests = value("cases"), value("controls")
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
    slope = load("amplitude", "258-amplitude")
    phases = load("lattice", "259-single", "constants")
    a = load("gram", "251-gramrate")["a"]
    angles = {r["item"]: (Q(r["lower"]), Q(r["upper"]))
              for r in source("angles", "236-ordinal")}
    pi = Q("3.14159"), Q("3.14160")
    E = slope["Estar"]
    s, c = angles["sine"], angles["cosine"]
    M = take("M", ratio(add(point(1), c, scale(-2, times(c,c))), times(c,s)))
    regular = take("four", ratio(times(pi, s, a), times(M, c)))
    test("four", regular[0]-6)

    for r in [1, -1]:
        tag = f"profile_{r}"
        s0 = scale(2, E)
        z = root(add(times(s0,s0), point(1)))
        y = take(tag+"_y", scale(Q(1,2), add(s0, z, point(-r))))
        x = take(tag+"_x", add(y, point(r)))
        test(tag+"_positive", min(y[0], x[0]))
        agree(tag+"_identity", times(x,y), times(E,add(y,x)))
        test(tag+"_sides", -times(minus(s0,x), minus(s0,y))[1])
        alt = add(s0, point(r))
        delta = minus(times(E, add(s0,alt)), times(s0,alt))
        test(tag+"_false", min(s0[0],alt[0],absolute(delta)[0]))

    def cot(m):
        return scale(1 if m > 0 else -1, phases["cot_"+str(abs(m))])
    for tag in ("scale", "offset"):
        bills = {}
        for r in (3,2,1,0):
            name = f"{tag}_S{r}"
            w, h, v = [], [], []
            labels = [j-r for j in range(4) if j != r]
            for m in labels:
                C = cot(m)
                h.append(add(point(1), times(C,C)))
                v.append(minus(times(slope[tag], C), scale(m, times(pi,h[-1]))))
            pivots = [(1,2),(0,2),(0,1)]
            for i, (a0,b0) in enumerate(pivots):
                if abs(labels[a0]) == abs(labels[b0]):
                    w.append(point(0))
                else:
                    w.append(scale((-1)**i, minus(h[a0],h[b0])))
            weights = add(*map(absolute,w))
            signal = add(*(times(x,y) for x,y in zip(v,w)))
            level = take(name+"_signed", ratio(signal, weights))
            optimum = take(name, scale(Q(1,2), times(absolute(level),a)))
            bills[f"S{r}"] = optimum

            def side(pair):
                if pair == point(0):
                    return point(0)
                assert pair[0]*pair[1] > 0
                return level if pair[0] > 0 else scale(-1,level)
            aim = [side(x) for x in w]
            # Solve the two independent row equations at the widest separation.
            i, j = min(pivots, key=lambda ab: (-abs(sum(h[ab[1]])-sum(h[ab[0]])), ab))
            take(name+"_pair", point(10*i+j))
            y = [minus(c,e) for c,e in zip(v,aim)]
            p = take(name+"_tilt", ratio(minus(y[j],y[i]), minus(h[j],h[i])))
            b = take(name+"_intercept", minus(y[i], times(p,h[i])))
            err = [minus(z, add(b,times(p,H))) for z,H in zip(v,h)]
            for k in range(3):
                agree(name+"_fit"+str(k), err[k], aim[k])
            sup = tuple(max(col) for col in zip(*map(absolute,err)))
            actual = take(name+"_fit", times(scale(Q(1,2),a),sup))
            agree(name+"_dual", actual, optimum)
        for j in (0,1):
            agree(tag+"_mirror"+str(j), bills[f"S{j}"], bills[f"S{3-j}"])
        for r, s1 in [(1,2),(0,3)]:
            key = f"{tag}_{r}{s1}"
            i, j = [k for k in range(4) if k not in (r,s1)]
            contrast = absolute(minus(cot(i-r), cot(j-r)))
            omega = absolute(phases[key+"_omega"])
            for m in range(3):
                label = f"{key}_{m}"
                shift = phases[label+"_shift"]
                k = floor(sum(shift)/2)
                assert phases[label+"_floor"] == point(k)
                center = point(Q(2*k+1, 2))
                d = minus(point(Q(1,2)), absolute(minus(shift, center)))
                assert d == phases[label+"_gap"]
                test(label+"_positive_gap", d[0])
                d = max(Q(0), d[0]), d[1]
                suffix = f"D{r}{s1}{m}"
                bills[suffix] = take(tag+"_"+suffix,
                                     scale(Q(1,4), times(a, d, omega, contrast)))

        thresholds = []
        for limit in range(3):
            eligible = {k: vals for k, vals in bills.items()
                        if k.startswith("S") or 2-int(k[-1]) <= limit}
            k = tag+"_allow"+str(limit)
            price = take(k, tuple(min(v) for v in zip(*eligible.values())))
            test(k+"_positive", price[0])
            test(k+"_four", regular[0]-price[1])
            if tag == "scale":
                forecast = ["D031"] if limit else ["S1","S2"]
            else:
                forecast = [["D032"],[],["D120"]][limit]
            if forecast:
                sep = min(z[0]-bills[y][1] for x,z in eligible.items()
                          if x not in forecast for y in forecast)
                test(k+"_leader", sep)
            thresholds.append(price)
        full, partial, any_value = thresholds
        test(tag+"_reduction", full[0]-any_value[1])
        if tag == "scale":
            test(tag+"_limit", min(full[0]-1, 3-full[1]))
            test(tag+"_open", 1-any_value[1])
            test(tag+"_one", min(v[0] for k,v in bills.items()
                                 if k.startswith("D") and k.endswith("0"))-partial[1])
        else:
            test(tag+"_limit", 1-full[1])
            test(tag+"_open", Q(2,5)-any_value[1])
            test(tag+"_one", partial[0]-any_value[1])
        if details:
            print("262 checked", tag, "three substitution policies")
    assert not tests and not recorded
    print("262 verified both instruments")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
