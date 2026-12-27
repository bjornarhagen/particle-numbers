"""Recompute independent cosine moments and orthogonal projections."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = 1 << 80
ANGLE = 1 << 43     # x/4 at the dyadic endpoints
ORDER = 128
LC = lcm(*range(1, 146))
NSET = (3, 5, 6, 11, 20)
ROOT2 = Q(71, 100)


def data(name):
    path = HERE/(name+".csv")
    if not path.is_file():
        if name == "modes":
            path = HERE.parent/"225-halforder"/"modes.csv"
        else:
            path = HERE.parent/"221-adjoint"/("traces.csv" if name == "traces" else "bounds.csv")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def lo(t):
    return Q((BASE*t)//1, BASE)


def hi(t):
    return -lo(-t)


def match(row, x, key=""):
    low = row[key+"low"] if key else row["lower"]
    high = row[key+"high"] if key else row["upper"]
    if x is None:
        assert low == high == ""
        return
    a, b = x
    assert Q(low) == lo(a)
    if b is None:
        assert high == ""
    else:
        assert a <= b and Q(high) == hi(b)


def root(x, up=True):
    assert x >= 0
    m = isqrt((x.numerator << 160)//x.denominator)
    assert m*m <= x*BASE**2 < (m+1)**2
    return Q(m+int(up and m*m < x*BASE**2), BASE)


def extent(values):
    vals = tuple(values)
    return min(vals), max(vals)


def interval(x, delta):
    return x-delta, x+delta


def absmax(pair):
    return max(abs(t) for t in pair)


def lowabs(pair):
    if pair[0] <= 0 <= pair[1]:
        return Q(0)
    return min(abs(t) for t in pair)


def cos_poly(a, b, n):
    # Form the complete polynomial by Horner's rule before integrating.
    a *= n
    b *= n
    s = 1
    out = [1]
    for j in reversed(range(ORDER)):
        out = [a*u+b*v for u, v in zip(out+[0], [0]+out)]
        s *= ANGLE*(j+1)
        if j % 2 == 0:
            out[0] += s*(-1)**(j//2)
    return out


def components():
    total = {(label, n): 0 for n in NSET for label in ("XY" if n == 20 else "Y")}
    absolute = {"X": 0, "Y": 0}
    start = -Q((48707084491 << 40)//10**10, 1 << 40)
    x0 = start
    for record in sorted(data("traces"), key=lambda r: int(r["j"])):
        x = Q(record["left"])
        width = Q(record["width"])
        assert x0 == x and width > 0
        x0 += width
        a, b = int(x*ANGLE/4), int(width*ANGLE/4)
        assert Q(4*a, ANGLE) == x and Q(4*b, ANGLE) == width
        spectra = {n: cos_poly(a, b, n) for n in NSET}
        for label in "XY":
            row = list(map(int, record[label].split()))
            assert len(row) == 17
            absolute[label] += 2*b*sum(abs(c)*(LC//(k+1)) for k, c in enumerate(row))
            terms = [sum(c*(LC//(k+j+1)) for k, c in enumerate(row))
                     for j in range(ORDER+1)]
            for n, poly in spectra.items():
                if (label, n) in total:
                    total[label, n] += 2*b*sum(c*d for c, d in zip(poly, terms))
    assert x0 == -start
    base = LC*ANGLE*BASE
    out = {}
    for (label, n), value in total.items():
        dt = Q(25**129, factorial(129))+Q(12+15*n, 4*10**11)
        estimate = lo(Q(value, base*ANGLE**128*factorial(128)))
        out[label, n] = estimate, dt*Q(absolute[label], base)+Q(1, BASE)
    return out


def slopes():
    out = []
    for j, r in enumerate(data("modes")):
        assert int(r["n"]) == j
        b, i, db, di = (Q(r[k]) for k in ("B", "I", "eB", "eI"))
        assert db >= 0 and di >= 0
        out.append((b, 4*b+i, db, 4*db+di))
    assert len(out) == 65
    return out


def restricted(group, measurements, src, response_err):
    samples = []
    for k in group:
        # Real-even dual vectors have repeated entries at ±k.
        samples.extend([measurements[k]]*(2 if k else 1))
    b, h, db, dh = zip(*samples)

    def norm_sq(vec):
        return sum(x*x for x in vec)

    b2 = norm_sq(b)
    bound_b = src["eps_B"][1]+root(norm_sq(db))
    bound_h = response_err+root(norm_sq(dh))
    if b2 <= bound_b*bound_b:
        return None, None
    proj = sum(z*y for z, y in zip(h, b))/b2
    h2 = norm_sq([z-proj*y for z, y in zip(h, b)])
    err = bound_h+abs(proj)*bound_b
    left = max(0, (b2-bound_b**2)*root(h2, False)/b2-err)
    right = root(h2)+err
    nlo, nhi = src["numerator"]
    return (left, right), (nlo/right, nhi/left if left else None)


def verify(details):
    inputs = {r["item"]: (Q(r["lower"]), Q(r["upper"])) for r in data("adjoint")}
    modes = slopes()
    harmonic = components()
    checks = {r["test"]: r for r in data("controls")}
    bands = {(r["type"], int(r["n"])): r for r in data("bands")}
    pairs = {(int(r["a"]), int(r["b"]), int(r["tightened"])): r for r in data("pairs")}
    assert (len(checks), len(bands), len(pairs)) == tuple(len(data(k)) for k in ("controls", "bands", "pairs"))
    failures = []

    def test(key, interval_, good=None):
        rec = checks.pop(key)
        match(rec, interval_)
        if good is None:
            assert rec["passed"] == ""
        else:
            assert int(rec["passed"]) == good
            if not good:
                failures.append(key)

    def above(key, x):
        test(key, (x, x), x > 0)

    def inside(key, x, a, b):
        complete = x is not None and x[1] is not None
        test(key, x, (Q(a) < x[0] <= x[1] < Q(b)) if complete else None)

    norm = inputs["norm_B"]
    best = inputs["S0"]
    assert inputs["B_4"][0] > 0 and inputs["I_4"][1] < -best[1]
    arg = extent(a*a-b*b for a, b in product(inputs["norm_I"], best))
    gstar = -root(arg[1])/norm[0], -root(arg[0], False)/norm[1]
    test("gamma_star", gstar, True)
    estimates = {}
    limits = {}
    assert ROOT2**2 > Q(1, 2)
    for j, (b, h, db, dh) in enumerate(modes):
        q = ROOT2 if j else Q(1)
        x = interval(b, db+q*inputs["eps_B"][1])
        z = interval(h, dh+q*inputs["eps_H_shared"][1])
        estimates[j] = (x, z)
        rec = bands.pop(("single", j))
        match(rec, x, "B_")
        match(rec, z, "H_")
        gamma = response = cost = None
        if lowabs(x) > 0:
            gamma = extent((a-4*y)/y for a, y in product(z, x))
            dist = extent(a-y for a, y in product(gamma, gstar))
            sizes = extent(s*s+(r*t)**2 for s, r, t in
                           product(best, norm, (lowabs(dist), absmax(dist))))
            response = root(sizes[0], False), root(sizes[1])
            cost = extent(a/d for a, d in product(inputs["numerator"], response))
        match(rec, gamma, "gamma_")
        match(rec, response, "S_")
        match(rec, cost, "cost_")
        limits[j] = cost
    above("all_slopes", min(lowabs(x) for x, _ in estimates.values()))
    for i, key in enumerate("BH"):
        z = extent(a+b for a, b in product(estimates[1][i], estimates[2][i]))
        test("translation_"+key, z, z[0] <= 0 <= z[1])
    for j in (1, 2):
        inside("split_"+str(j), limits[j], "0.7", "0.81")
    if all(limits[j] for j in (1, 2)):
        low, high = zip(limits[1], limits[2])
        above("same_ratio", min(high)-max(low))
    inside("cheap_20", limits[20], "0.01", "0.04")
    if limits[4]:
        above("single_4", limits[4][0]-Q(21, 20))
    others = [v[0] for j, v in limits.items() if j != 20 and v]
    if others:
        above("resolved_singles", min(others)-Q(1, 25))

    def component(tag):
        val, err = harmonic[tag, 20]
        return interval(val, err+inputs["eps_"+tag][1]*ROOT2)
    kr = extent(x/y for x, y in product(inputs["k"], inputs["s"]))
    nr = extent(x/y for x, y in product(inputs["Z"], inputs["s"]))
    x = component("X")
    y = component("Y")
    shift = extent(-a*b for a, b in product(kr, x))
    test("X_20", x, x[1] < 0)
    test("Y_20", y, y[0] > Q(3, 100))
    test("shift_20", shift, shift[1] < -Q(3, 100))
    merged = extent(a+b for a, b in product(y, shift))
    alt = estimates[20][0]
    above("overlap_20", min(merged[1], alt[1])-max(merged[0], alt[0]))
    above("small_20", Q(3, 20)*min(lowabs(y), lowabs(shift))-absmax(alt))

    def adjust(group):
        vals, errs = zip(*(harmonic["Y", j] for j in group))
        bound = sum(root(2*(a*a+b*b)) for a, b in (vals, errs))+inputs["eps_Y"][1]
        cap = min(inputs["nominal_X"][1], inputs["eps_X"][1]+bound/lowabs(kr))
        shared = extent(i+4*j for i, j in product(nr, kr))
        return (inputs["eps_U"][1]+4*inputs["eps_Y"][1]+absmax(shared)*inputs["eps_X"][1]+
                (nr[1]-nr[0]+4*(kr[1]-kr[0]))*cap/2)

    epsilon = inputs["eps_H_shared"][1]
    previous = None
    for power in range(1, 7):
        n = 1 << power
        rec = bands.pop(("prefix", n))
        for label in ("B_", "H_", "gamma_"):
            match(rec, None, label)
        resp, cost = restricted(range(n+1), modes, inputs, epsilon)
        match(rec, resp, "S_")
        match(rec, cost, "cost_")
        test("prefix_"+str(n), cost, cost is not None and cost[1] is not None)
        if previous and cost and cost[1] is not None:
            above("better_"+str(n), previous[0]-cost[1])
        previous = cost
    if previous and previous[1] is not None:
        above("within_six_percent", Q(53, 50)*inputs["C0"][0]-previous[1])
    featured = ((3, 5), (6, 11))
    prices = {}
    count = 0
    for group in combinations(range(65), 2):
        for sharp in range(2 if group in featured else 1):
            err = adjust(group) if sharp else epsilon
            assert err <= epsilon
            resp, cost = restricted(group, modes, inputs, err)
            rec = pairs.pop((*group, sharp))
            match(rec, resp, "S_")
            match(rec, cost, "cost_")
            prices[group, sharp] = cost
            count += int(cost is not None and cost[1] is not None and not sharp)
            if group == (1, 2):
                test("singular", resp, resp is not None and resp[0] == 0)
    for group in featured:
        inside("leaders_"+str(group[0]), prices[group, 1], "2.5", "2.8")
    for flag, label in enumerate(["initial_gap", "tight_gap"]):
        x, y = (prices[g, flag] for g in featured)
        if x and y and y[1] is not None:
            gap = x[0]-y[1]
            test(label, (gap, gap), gap > 0 if flag else None)
    others = [cost[0] for (g, sharp), cost in prices.items() if g not in featured and not sharp and cost]
    if others:
        gap = min(others)-Q(27, 10)
        test("others", (gap, gap), gap > 0 and len(others) == 2078)
    inside("pair_0_4", prices[(0, 4), 0], 4, 5)
    inside("pair_1_4", prices[(1, 4), 0], 6, 7)
    assert not (pairs or checks or bands)
    if details:
        for k in (0, 1, 2, 4, 20):
            print("single", k, *(float(q) for q in limits[k] or []))
        for g in featured:
            print("tight", g, *(float(q) if q is not None else None for q in prices[g, 1] or []))
        print("226 positive lower response on", count, "of 2080 pairs")
    print("226 verified. Failed forecasts or tests", failures)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
