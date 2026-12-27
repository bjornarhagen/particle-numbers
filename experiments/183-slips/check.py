"""Independent first-zero audit. The trajectory itself requires 156's full verification."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 2**80
B = Q(26, 10**15)
POSITION = 5*B
FIRST, SECOND = Q(1, 10**10), Q(1, 5000000)


def table(name):
    csv.field_size_limit(2000000)
    file = HERE/(name+".csv")
    if name in ("steps", "attempts"):
        # Repository checks always use the independently verified sibling.
        # A standalone build stages its own copies with the driver.
        reference = HERE.parent/"156-persist"
        if HERE.parent.name == "experiments" or reference.is_dir():
            file = reference/file.name
    with file.open(newline="") as f:
        yield from csv.DictReader(f)


def checks(name, expected):
    source = list(table(name))
    assert len(source) == len(expected)
    for r in source:
        values = tuple(Q(x) for x in list(r.values())[1:])
        required = expected.pop(r["test"])
        assert required == values, (name, r, required)
    assert not expected


def budgets(rows):
    scale = 2**248*lcm(*range(1, 50))
    integral = sum(Q(int(r["integral"]), scale) for r in rows)
    y = max(Q(int(r["Y128"]), 2**128) for r in rows)
    cap = max(Q(int(r["upper"]), 2**160) for r in rows)
    v = (20*149+28)*B+POSITION/4
    slope = 4*149*FIRST+4*42*4000*POSITION+96*28*B
    entries = {"Y": (y, B), "integral": (integral, B), "radius": (cap, 36),
               "u": (6+POSITION, 7), "modes": (769, 784),
               "slope": (257*192**2, 16000000), "lip": (Q(2353, 16), 149),
               "first": (v, FIRST), "second": (slope, SECOND)}
    checks("bounds", {key: (x, z, int(x < z)) for key, (x, z) in entries.items()})
    assert all(x < z for x, z in entries.values())


def derivative(a, t, x, s, opposite=0):
    num = 0
    p, q = s.numerator, s.denominator
    for j in range(t, 17):
        spatial = sum((l**x)*c*(1-2*((l*opposite) % 2))
                      for l, c in enumerate(a[j], -128))
        num += spatial*comb(j, t)*factorial(t)*p**(j-t)*q**(16-j)
    return Q(num, S*q**(16-t))


def endpoints(a):
    low, high = [Q(k, 10**10)*16-77 for k in (48707084490, 48707084492)]

    def norm(t, x):
        return Q(sum(comb(j, t)*factorial(t)*sum(abs(c*l**x) for l, c in enumerate(a[j], -128))
                     for j in range(t, 17)), S)

    def point(label, x):
        test = (x > 0 if label in ("strip_angle_min", "start_min") else x < 0)
        assert test, (label, x)
        values[label] = (x, x, 1)

    def bracket(label, f, variation, lower=None, upper=None):
        u, v = f-variation, f+variation
        assert (lower is None or u > lower) and (upper is None or v < upper)
        values[label] = (u, v, 1)
        return u, v

    values = {}
    point("start_min", derivative(a, 0, 0, low)-POSITION)
    point("end_max", derivative(a, 0, 0, high)+POSITION)
    point("strip_angle_min", derivative(a, 0, 1, 0)-norm(1, 1)-norm(0, 2)/128-4*FIRST)
    point("strip_time_max", 16*(derivative(a, 1, 0, 0)+norm(2, 0))+FIRST)
    dt = high-low
    bracket("opposite", derivative(a, 0, 0, low, 1), POSITION+dt*norm(1, 0), Q(93, 100))
    u, v = bracket("velocity", 16*derivative(a, 1, 0, low), FIRST+dt*16*norm(2, 0),
                   Q(-378, 1000), Q(-377, 1000))
    g, h = bracket("slope", derivative(a, 0, 1, low)/4, FIRST+dt*norm(1, 1)/4,
                   Q(120, 1000), Q(121, 1000))
    c, d = bracket("curvature", -derivative(a, 0, 2, low)/16, SECOND+dt*norm(1, 2)/16,
                   Q(-544, 1000), Q(-543, 1000))
    assert d-u/2 < 0 and v*g < 0
    values.update(jacobian=(u*h, v*g, 1), drag=(-v/2, -u/2, 1),
                  acceleration=(c-v/2, d-u/2, 1))
    checks("nodes", values)


def product(a, b, i, j):
    return sum(comb(i, r)*comb(j, s)*a[r, s]*b[i-r, j-s]
               for r in range(i+1) for s in range(j+1))


def jet(axis, orientation, reaction):
    # Derivatives at launch, not Taylor coefficients.
    u = {(0, x): Q(int(x == 0)) for x in range(11)}
    v = {(0, x): Q(0) for x in range(11)}
    for x in range(10):
        u[1, x] = Q(0)
        n = x % 4
        sine = 1 if n == 1 else (-1 if n == 3 else 0)
        v[1, x] = sine*(Q(2*(-1)**axis, 4**x)+Q(orientation, 2**x)) if orientation else Q(0)
    multiplier = {}
    for i in range(9):
        for j in range(9-i):
            mult = int(i == 0 and j == 0)
            if reaction:
                mult -= product(u, u, i, j)+product(v, v, i, j)
            multiplier[i, j] = mult
        for a in (u, v):
            for j in range(9-i):
                a[i+2, j] = a[i, j+2]-a[i+1, j]/2+product(multiplier, a, i, j)
    return [u[i, 0]/factorial(i) for i in range(11)]


def local():
    wanted = {(name, i) for name in ("original", "reflected", "linear") for i in (0, 1)}
    for row in table("mechanism"):
        name, x = row["launch"], int(row["axis"])
        wanted.remove((name, x))
        nonlinear = name != "linear"
        reflected = name == "reflected"
        base = jet(x, 0, nonlinear)
        active = jet(x, -1 if reflected else 1, nonlinear)
        diff = [s-t for s, t in zip(active, base, strict=True)]
        assert diff == [Q(row[f"t{k}"]) for k in range(11)]
        if nonlinear:
            j, den = (10, 3686400) if x != int(reflected) else (6, 180)
            assert not any(diff[:j]) and diff[j] == Q(-1, den)
        else:
            assert not any(diff)
    assert not wanted
    assert Q(factorial(2)*factorial(2), factorial(6)) == Q(1, 180)
    assert Q(2*factorial(2)*factorial(6)+2*factorial(4)**2,
             64**2*factorial(10)) == Q(1, 3686400)


def center(values, y, q, reflected):
    # Horner in z=exp(i theta) and its conjugate, evaluated exactly.
    x = (q*q-y*y)*(-1 if reflected else 1)
    z = 2*q*y
    h = q*q+y*y
    first, last = values[-1], values[0]
    a, b, factor = 0, 0, 1
    for k in range(127, -1, -1):
        factor *= h
        first, a = x*first-z*a+values[128+k]*factor, z*first+x*a
        last, b = x*last+z*b+(values[128-k]*factor if k else 0), x*b-z*last
    return max(abs(first+last), abs(a+b)), factor


def cover(row, a):
    # Work with dyadic fractions in s and y. Each visit proves a complete
    # rectangle or partitions it into a complementary pair.
    dt = sum(j*sum(map(abs, c)) for j, c in enumerate(a))
    dx = sum(abs(l*x) for c in a for l, x in enumerate(c, -128))
    flip = int(row["chart"])
    boxes = solved = bad = time_depth = space_depth = 0
    margin = None

    @lru_cache(maxsize=128)
    def evaluate(s):
        x, y = s.numerator, s.denominator
        acc = a[-1]
        mult = 1
        for col in reversed(a[:-1]):
            mult *= y
            acc = [u*x+v*mult for u, v in zip(acc, col, strict=True)]
        return acc, mult

    def visit(t0, t1, y0, y1, p, r, start):
        nonlocal boxes, solved, bad, time_depth, space_depth, margin
        time_depth = max(p, time_depth)
        space_depth = max(r, space_depth)
        boxes += 1
        t, y = (t0+t1)/2, (y0+y1)/2
        values, factor = evaluate(t)
        num, den = center(values, y.numerator, y.denominator, flip)
        time_cost, angle_cost = dt*(t1-t0)/2, dx*(y1-y0)
        penalty = time_cost+angle_cost+S*POSITION
        slack = num*penalty.denominator-den*factor*penalty.numerator
        if slack > 0:
            lower = slack//(penalty.denominator*den*factor)
            margin = lower if margin is None else min(margin, lower)
            solved += 1
        elif p == 20 and r-start == 20:
            bad += 1
        elif p == 20 or (r-start < 20 and time_cost < angle_cost):
            visit(t0, t1, y0, y, p, r+1, start)
            visit(t0, t1, y, y1, p, r+1, start)
        else:
            visit(t0, t, y0, y1, p+1, r, start)
            visit(t, t1, y0, y1, p+1, r, start)

    if int(row["initial"]) == 8:
        for depth in range(8, 0, -1):
            visit(Q(0), Q(1), Q(1, 2**depth), Q(2, 2**depth), 0, depth, depth)
    else:
        visit(Q(0), Q(1), Q(0), Q(1), 0, 0, 0)
    evaluate.cache_clear()
    result = [boxes, solved, bad, time_depth, space_depth, margin]
    fields = "tested excluded unresolved time_depth angle_depth margin80".split()
    assert result == [int(row[k]) for k in fields], (row, result)


def run(full, details):
    proof, = [r for r in table("attempts") if r["id"] == "2" and r["input"] == "exact"]
    assert (proof["status"], proof["step"]) == ("permanent", "208")
    assert [int(proof[k]) for k in ("K", "degree", "rate", "bits")] == [128, 16, 16, 80]
    data = [r for r in table("steps") if r["id"] == "2"]
    assert [int(r["step"]) for r in data] == list(range(1, 209))
    assert data[-1]["Y128"] == proof["Y128"]
    budgets(data)
    local()
    boxes = list(table("boxes"))
    assert len(boxes) == 416
    for i, proof_row in enumerate(data, 1):
        flat = list(map(int, proof_row["coefficients"].split()))
        assert len(flat) == 17*257
        a = [flat[j:j+257] for j in range(0, len(flat), 257)]
        if i == 78:
            endpoints(a)
        for chart in (0, 1):
            row = boxes[2*(i-1)+chart]
            assert (int(row["step"]), int(row["chart"])) == (i, chart)
            count = 8 if i == 78 and not chart else 1
            assert int(row["initial"]) == count
            assert int(row["tested"]) == (int(row["excluded"])+int(row["unresolved"]))*2-count
            assert int(row["time_depth"]) <= 20 and int(row["angle_depth"]) <= 20+(8 if count == 8 else 0)
            if full:
                cover(row, a)
        if full and i % 16 == 0:
            print("183 independent coverage", i, flush=True)
    if details:
        for row in table("nodes"):
            print(row["test"], float(Q(row["lower"])), float(Q(row["upper"])))
        for key in ("tested", "excluded", "unresolved"):
            print(key, sum(int(r[key]) for r in boxes))
        print("minimum bound", min(int(r["margin80"]) for r in boxes)/S)
    assert all(int(r["unresolved"]) == 0 for r in boxes), "Unresolved box"
    print("183", "partition replay" if full else "conditional audit", "passed, assumes 156 proof")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
