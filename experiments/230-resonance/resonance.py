"""230. Two high-frequency limits of the slope-constrained velocity cost."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "adjoint": "221-adjoint/bounds.csv", "terms": "226-restricted/controls.csv",
    "bands": "226-restricted/bands.csv", "limits": "212-equality/limits.csv",
    "rays": "212-equality/rays.csv",
}
SCALE = 1 << 80
T = F("4.8707084490"), F("4.8707084492")
PI = F("3.14159265358979323846"), F("3.14159265358979323847")


def read(tag):
    path = HERE/(tag+".csv")
    if not path.exists():
        path = HERE.parent/FILES[tag]
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def write(tag, keys, rows):
    with (HERE/(tag+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(keys.split())
        out.writerows(rows)


def enclosed(z):
    return F(floor(z[0]*SCALE), SCALE), F(ceil(z[1]*SCALE), SCALE)


def point(x):
    return F(x), F(x)


def add(*vals):
    return sum(x for x, _ in vals), sum(y for _, y in vals)


def times(c, a):
    return (c*a[0], c*a[1]) if c >= 0 else (c*a[1], c*a[0])


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def mul(a, b):
    v = [x*y for x in a for y in b]
    return min(v), max(v)


def div(a, b):
    assert b[0]*b[1] > 0
    return mul(a, (1/b[1], 1/b[0]))


def abs_range(a):
    return (0 if a[0] <= 0 <= a[1] else min(map(abs, a)), max(map(abs, a)))


def square(z):
    lo, hi = abs_range(z)
    return lo**2, hi**2


def sqrt_lo(x):
    assert x >= 0
    return F(isqrt(floor(SCALE**2*x)), SCALE)


def sqrt_hi(x):
    y = sqrt_lo(x)
    return y if y*y == x else y+F(1, SCALE)


def sqrt_interval(z):
    return sqrt_lo(z[0]), sqrt_hi(z[1])


def expand(z, error):
    return z[0]-error, z[1]+error


def midpoint(z):
    return sum(z)/2


def certify_pi():
    def arc(d, n):
        return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    assert PI[0] < 16*arc(5, 20)-4*arc(239, 19)
    assert PI[1] > 16*arc(5, 19)-4*arc(239, 20)


def trig(y):
    m = floor(midpoint(y)/midpoint(PI)+F(1, 2))
    reduced = sub(y, times(m, PI))
    x = F(floor(midpoint(reduced)*2**64), 2**64)
    assert abs(x) <= 2
    e = max(abs(t-x) for t in reduced)+F(2**33, factorial(33))
    vals = []
    for first in (1, 0):
        v = sum((-1)**(m+j//2)*x**j/factorial(j) for j in range(first, 33, 2))
        vals.append(enclosed((v-e, v+e)))
    return vals


def spacing(time):
    l, r = div(time, times(4, PI))
    a, b, c, d = l.numerator, l.denominator, r.numerator, r.denominator
    mleft, mright = b, d
    for m in range(1, 1_000_001):
        k, j = divmod(m*a, b)
        far = (k+1)*d-m*c
        if j == 0 or far <= 0:
            break
        mleft, mright = min(mleft, j), min(mright, far)
    else:
        m = 1_000_001
    delta = min(F(mleft, b), F(mright, d))
    assert m > 1 and delta > 0
    return m, delta


def ray_bounds():
    # Items in 212, including I=integral of Q, use integer units of 2^-72.
    def scaled(row, left="lower", right="upper"):
        return F(int(row[left]), 2**72), F(int(row[right]), 2**72)
    limits = {r["item"]: scaled(r) for r in read("limits") if int(r["slabs"]) == 128}
    ray = [{k: point(0) for k in "PIMRL"}]
    for row in read("rays"):
        if int(row["slabs"]) == 128:
            assert len(ray) == int(row["step"])
            ray.append({k: scaled(row, k+"lo", k+"hi") for k in "PIMRL"})
    assert len(ray) == 79 and all(ray[78][k] == limits[k] for k in "PIMRL")

    def block(l, j):
        width = sub(T, point(F(l, 16))) if j == 78 else point(F(j-l, 16))
        def integral(key):
            return sub(times(F(17, 16), width), sub(ray[j][key], ray[l][key]))
        r, u = integral("R"), integral("I")
        a, h = (3*r[1]-u[0])/8, (3*u[1]-r[0])/8
        assert min(a, h) >= 0
        return width[1], a, h

    mids = []
    loss, cost = F(0), []
    for j in range(1, 79):
        w, a, h = block(j-1, j)
        ej = sum(F(1-j, 64)**k/factorial(k) for k in range(21))
        q = ray[j]["I"][0]-17*w/16, ray[j-1]["I"][1]+17*w/16
        assert q[0] <= q[1]
        mids.append(midpoint(q))
        u = min(abs_range(ray[r]["P"])[1] for r in (j, j-1))+2*sqrt_hi(a*h)
        loss += w*(ej*(q[1]-q[0])/2)**2
        cost.append(w*(ej*u)**2)

    mids.append(F(0))
    approx = add(*(times(mids[j-1]-mids[j], ray[j]["M"]) for j in range(1, 79)))
    aq = expand(approx, sqrt_hi(block(0, 78)[1]*loss))
    def bound(l, j):
        return sqrt_hi(block(l, j)[2]*sum(cost[l:j]))
    full = bound(0, 78)
    grouped = sum(bound(i, min(i+4, 78)) for i in range(0, 78, 4))
    return limits, aq, full, grouped


def run():
    certify_pi()
    bounds, checks, phases = [], [], []
    def keep(key, z):
        assert z[0] <= z[1]
        bounds.append((key, *enclosed(z)))
        return z
    def test(key, margin):
        checks.append((key, *enclosed(point(margin)), int(margin > 0)))
    def inside(key, z, x, y):
        test(key, min(z[0]-F(x), F(y)-z[1]))

    src = {r["item"]: (F(r["lower"]), F(r["upper"])) for r in read("adjoint")}
    terms = {r["test"]: (F(r["lower"]), F(r["upper"])) for r in read("terms")}
    actual = {int(r["n"]): (F(r["B_low"]), F(r["B_high"])) for r in read("bands")
              if r["type"] == "single"}
    assert set(actual) == set(range(65))
    cert, aq, full, grouped = ray_bounds()
    keep("aQ", aq)
    keep("bP_full", point(full))
    keep("bP_grouped", point(grouped))
    mixed = keep("F", expand(aq, min(full, grouped)))
    p, d, z = (src[t] for t in ("P", "d", "Z"))
    D, M, L = (cert[t] for t in "IML")
    assert max(p[0], cert["P"][0]) <= min(p[1], cert["P"][1])
    k = div(src["k"], src["s"])
    zd = div(mul(z, d), src["s"])
    b1 = keep("b1", mul(d, sub(times(F(1, 2), p), k)))
    b2 = keep("b2", mul(d, sub(times(F(1, 2), mul(k, D)), times(F(1, 4), L))))
    i1 = keep("i1", sub(times(-2, M), zd))
    i2 = keep("i2", add(mixed, point(-1), times(F(1, 2), mul(zd, D))))
    inside("b1", b1, ".9", "1")
    inside("b2", b2, "3.9", "4.5")
    assert b1[0] > 0 and b2[0] > 0
    star = terms["gamma_star"]

    def rate(r):
        den = sqrt_interval(add(square(src["S0"]), mul(square(src["norm_B"]), square(sub(r, star)))))
        return div(src["numerator"], den)

    g = keep("generic_ratio", div(i1, b1))
    cost_g = keep("generic_cost", rate(g))
    inside("generic_ratio", g, "-7.3", "-6.7")
    inside("generic_cost", cost_g, ".29", ".37")
    r0 = keep("ratio_zero", div(i2, b2))
    r1 = keep("ratio_one", div(add(i1, i2), add(b1, b2)))
    near = keep("ratio_hull", (min(r0[0], r1[0]), max(r0[1], r1[1])))
    near_cost = keep("near_cost", rate(near))
    test("ratio_below", near[0]-g[1])
    test("ratio_above", 2*star[0]-g[1]-near[1])
    test("cost_separated", near_cost[0]-cost_g[1])
    test("cost_gap", near_cost[0]-cost_g[1]-F(".02"))

    n, delta = spacing(T)
    wide, wide_delta = spacing(expand(point(midpoint(T)), 5000*(T[1]-T[0])))
    for key, value in zip(("N", "delta", "wide_N", "wide_delta"), (n, delta, wide, wide_delta)):
        keep(key, point(value))
    test("density", n-10000)
    test("widened", n-wide)

    def status(z, target):
        lo, hi = mul(z, target)
        return int(lo > 0)-int(hi < 0)
    for n in range(1, 65):
        q = F(n, 4)
        h, g = trig(times(q, T))
        high = times(1/q, h)
        low = times(1/q**2, g)
        first = mul(b1, high)
        second = add(first, mul(b2, low))
        phases.append((n, *h, *g, *actual[n], *enclosed(first), *enclosed(second),
                       status(first, actual[n]), status(second, actual[n])))
        if n != 20:
            continue

        x = terms["X_20"]
        y = terms["Y_20"]
        test("no_free_node", -F(".6")-h[1])
        qtan = keep("z20", div(times(q, h), g))
        pole = keep("pole", div(times(-1, b2), b1))
        test("distance", 1-abs_range(sub(qtan, pole))[1])
        x1 = keep("X_first", mul(d, high))
        y1 = keep("Y_first", times(F(1, 2), mul(p, x1)))
        x2 = keep("X_second", sub(x1, times(F(1, 2), mul(mul(d, D), low))))
        y2 = keep("Y_second", sub(y1, times(F(1, 4), mul(mul(d, L), low))))
        for key, c in (("free", 0), ("damped", 1), ("linear", 17)):
            w = sqrt_interval(point(25-F(c, 16)))
            refx = keep("X_"+key, div(mul(d, trig(mul(w, T))[0]), w))
            refb = keep("B_"+key, times(-1, mul(k, refx)))
            test(key, -F(".12")-refb[1])

        shift = keep("change_shift", times(-1, mul(k, sub(x, refx))))
        keep("change_slope", y)
        corrected = keep("corrected", add(refb, shift, y))
        assert max(corrected[0], actual[n][0]) <= min(corrected[1], actual[n][1])
        for key, term in (("slope", y), ("shift", shift)):
            test(key+"_positive", term[0])
            test(key+"_alone", -refb[1]-term[1])
        for key, one, two, true in (("X", x1, x2, x), ("Y", y1, y2, y), ("B", first, second, actual[n])):
            a = keep(key+"_error1", abs_range(sub(one, true)))
            b = keep(key+"_error2", abs_range(sub(two, true)))
            test(key+"_improvement", a[0]-(4 if key == "B" else 1)*b[1])
        test("sign_miss", -mul(second, actual[n])[1])
    for idx, method in ((-2, "first"), (-1, "second")):
        for value, key in ((1, "right"), (-1, "wrong"), (0, "open")):
            keep(method+"_"+key, point(sum(p[idx] == value for p in phases)))
    test("more_signs", sum((p[-1] == 1)-(p[-2] == 1) for p in phases))
    write("phases", "n sin_lo sin_hi cos_lo cos_hi B_lo B_hi first_lo first_hi second_lo second_hi first_status second_status", phases)
    write("bounds", "item lower upper", bounds)
    write("controls", "test lower upper passed", checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
