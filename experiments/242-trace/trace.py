"""242. Single-group error bounds from trace asymptotics."""
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "scales": "232-subsequences/constants.csv", "ordinal": "236-ordinal/constants.csv",
    "response": "230-resonance/bounds.csv",
}
SCALE = 1 << 80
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


V = F(3, 8)
A = F(9, 4)
SEEDS = [F(x) for x in ("-3", "-1", "-1/4", "0", "1/2", "1", "7/3")]
LEVELS = [4096, 2**24]


def inputs(name):
    return {r["item"]: (F(r["lower"]), F(r["upper"])) for r in read(name)}


def cross(y):
    a, b, c, d = y
    if a == c or b == d:
        return None
    return (a-b)*(c-d)/((a-c)*(b-d))


def variation(t, v):
    def pair(i, j):
        return (v[i]-v[j])/(t[i]-t[j])
    return pair(0, 1)+pair(2, 3)-pair(0, 2)-pair(1, 3)


def angle_bounds(r, observed, n):
    if observed is None or 4*observed <= 1:
        return None
    box = min(r, observed), max(r, observed)
    radical = sqrt_interval(times(4, sub(box, point(F(1, 4)))))
    return div(point(n*abs(r-observed)), times(2, mul(PI, mul(box, radical))))


def exact(seed):
    t = [seed]
    for _ in range(3):
        assert t[-1]+V
        t.append((V*t[-1]-1)/(V+t[-1]))
    assert len(set(t)) == 4
    r = cross(t)
    assert r == (1+V*V)/(4*V*V)
    assert not any(variation(t, [v**j for v in t]) for j in range(3))
    cubic = variation(t, [v**3 for v in t])
    assert cubic == (t[0]-t[3])*(t[1]-t[2]) != 0

    p = (1-3*V**2)/(1+V**2)
    sin2 = 2*V/(1+V**2)
    gradient = [w/sin2/(1+v*v) for w, v in zip((1, p, -p, -1), t)]
    for k, x in enumerate(gradient):
        assert x == variation(t, [int(k == j) for j in range(4)])
    bias = variation(t, [-j*t[j] for j in range(4)])
    ss = (3*V**2-1)/(1+V**2)**2
    sc = V*(V**2-3)/(1+V**2)**2
    z, w = 2*seed/(1+seed**2), (seed**2-1)/(1+seed**2)
    assert bias == -2*(z*sc+w*ss)
    full = 1-2*V**2/(1+V**2) + V*(w*sc-z*ss)
    assert sum(map(abs, gradient)) == 2*full/sin2
    return t, r, bias, cubic, gradient


def run():
    constants, checks, rows = [], [], []
    def note(name, x):
        constants.append((name, *enclosed(x)))
        return x

    def test(name, x, weak=False):
        checks.append((name, *enclosed(point(x)), int(x >= 0 if weak else x > 0)))

    local, params, coeff = (inputs(tag) for tag in ("ordinal", "scales", "response"))
    s, c, amp = [local[k] for k in ("sine", "cosine", "amplitude")]
    lam = params["lambda"]
    test("branch", min(lam[0]-F(".387"), F(".388")-lam[1], s[0], c[0], amp[0]))
    test("spacing", local["short_spacing"][0]-F(".05"))
    test("gradient", 1-4*c[1]**2)
    for eta in (0, 1, 5, 6):
        u = div(point(eta), mul(amp, s))
        bias = sqrt_interval(add(times(4, square(s)), square(u)))
        term = mul(div(u, c), sub(point(1), times(2, square(c))))
        w = note(f"W_{eta}", mul(add(bias, term), div(c, times(2, mul(PI, s)))))
        if eta == 1:
            test("one", F(".20")-w[1])
        if eta == 5:
            test("five", F(".49")-w[1])
            test("safe", F(".5")-w[1])
        if eta == 6:
            test("six", w[1]-F(".5"))

    b, b2, i1, i2 = [coeff[x] for x in ("b1", "b2", "i1", "i2")]
    g = div(i1, b)
    for key, x in (("G", g), ("delta", div(sub(i2, mul(g, b2)), b)), ("beta", div(b2, b))):
        y = params[key]
        test(key, min(x[1], y[1])-max(x[0], y[0]), True)
    ratio = div(params["Lg"], params["C"])
    factor = sub(point(2), times(3, square(ratio)))
    shift = div(mul(params["delta"], factor), times(2, params["D"]))
    quadratic = note("quadratic", times(4, mul(amp, sub(shift, params["beta"]))))
    test("indeterminate", min(-quadratic[0], quadratic[1]))

    for n in LEVELS:
        regular, cubic, discrepancies = [], [], []
        for seed in SEEDS:
            t, r, bias, third, grad = exact(seed)
            cases = [("zero", [0]*4)] + [("noise", list(z)) for z in product((-5, 5), repeat=4)]
            cases.append(("cubic", [0]*4))
            for index, (kind, err) in enumerate(cases):
                c3 = 32 if kind == "cubic" else 0
                y = [F(1, 3)+A*v/(n+j)+(2-3*v**2+err[j]+c3*v**3)/(n+j)**2
                     for j, v in enumerate(t)]
                pred = bias+(c3*third+sum(x*h for x, h in zip(grad, err)))/A
                measured = cross(y)
                change = n*(measured/r-1) if measured is not None else None
                difference = None if change is None else abs(change-pred)
                angular = angle_bounds(r, measured, n)
                if c3:
                    cubic.append(angular)
                else:
                    regular.append(angular)
                    discrepancies.append(difference)
                bounds = ("", "") if angular is None else enclosed(angular)
                rows.append((n, seed, index, kind, *err, pred, measured, change, difference, *bounds))

        first = [x for x in regular if x is not None]
        second = [x for x in cubic if x is not None]
        discrepancies = [x for x in discrepancies if x is not None]
        note(f"regular_open_{n}", point(len(regular)-len(first)))
        note(f"cubic_open_{n}", point(len(cubic)-len(second)))
        error = max(discrepancies, default=F(0))
        highest = max((v[1] for v in first), default=F(1))
        lowest = max((v[0] for v in second), default=F(0))
        note(f"discrepancy_{n}", point(error))
        note(f"worst_{n}", point(highest))
        note(f"stress_{n}", point(lowest))
        if n == LEVELS[-1]:
            test("linear", F(".1")-error if len(discrepancies) == len(regular) else F(-1))
            test("regular", F(".5")-highest if len(first) == len(regular) else F(-1))
            test("cubic", lowest-F(".5"))

    write("constants", "item lower upper", constants)
    write("controls", "test lower upper passed", checks)
    write("trials", "n seed case kind e0 e1 e2 e3 prediction ratio change discrepancy lower upper", rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
