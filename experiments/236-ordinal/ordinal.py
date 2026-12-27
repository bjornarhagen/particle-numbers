"""236. Recovery of a crossing time from high-mode cost measurements."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "adjoint": "221-adjoint/bounds.csv", "terms": "226-restricted/controls.csv",
    "response": "230-resonance/bounds.csv", "bands": "226-restricted/bands.csv",
    "scales": "232-subsequences/constants.csv",
}
SCALE = 1 << 80
T = F("4.8707084490"), F("4.8707084492")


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


def trigonometry():
    x = sum(T)/8
    e = (T[1]-T[0])/8+F(5, 4)**25/factorial(25)
    return [enclosed(expand(point(sum((-1)**(j//2)*x**j/factorial(j)
                                       for j in range(i, 25, 2))), e)) for i in (1, 0)]


def median_ratio(values):
    ratios = []
    for j in (0, 4, 8):
        a, b, c, d = values[j:j+4]
        if None in (a, b, c, d):
            ratios.append(point(0))
            continue
        den = mul(sub(a, c), sub(b, d))
        if den == point(0):
            ratios.append(point(0))
        elif den[0]*den[1] > 0:
            ratios.append(div(mul(sub(a, b), sub(c, d)), den))
    # Unresolved denominator intervals give arbitrary ratios.
    if len(ratios) < 2:
        return None
    return sorted(r[0] for r in ratios)[-2], sorted(r[1] for r in ratios)[1]


def cot_step(x, u):
    if x is None:
        return u
    return (x*u-1)/(x+u) if x+u else None


def seq(u, origin):
    if origin.startswith("node"):
        x = None
        for _ in range(int(origin[4:])):
            x = cot_step(x, -u)
    else:
        x = F(origin)
    for _ in range(12):
        yield x
        x = cot_step(x, u)


def run():
    constants, controls, actual, robust = [], [], [], []
    def note(tag, value):
        constants.append((tag, *enclosed(value)))
        return value

    def test(tag, x, allow_zero=False):
        controls.append((tag, *enclosed(point(x)), int(x >= 0 if allow_zero else x > 0)))

    def within(tag, v, a, b):
        test(tag, min(v[0]-F(a), F(b)-v[1]))

    def load(tag):
        return {r["test" if tag == "terms" else "item"]: (F(r["lower"]), F(r["upper"]))
                for r in read(tag)}

    src, wave, scales = (load(k) for k in ("adjoint", "response", "scales"))
    k, A, s = (src[q] for q in ("numerator", "norm_B", "S0"))
    lam, D, delta, beta = (scales[q] for q in ("lambda", "D", "delta", "beta"))
    within("angle", lam, ".387", ".388")
    g = sub(load("terms")["gamma_star"], wave["generic_ratio"])
    test("overlap", min(g[1], D[1])-max(g[0], D[0]), True)
    test("signs", min(x[0] for x in (D, delta, beta, A, s, k)))
    z = note("second_root", sub(div(delta, mul(point(2), D)), beta))
    pole = note("pole", sub(point(0), beta))
    test("negative", -max(z[1], pole[1]))
    assert wave["N"] == point(312047) and wave["delta"][0] > 0
    sep = min(min((n*lam[0]) % 1, 1-(n*lam[1]) % 1) for n in range(1, 12))
    assert all(floor(n*lam[0]) == floor(n*lam[1]) for n in range(1, 12))
    note("short_spacing", point(sep))
    test("short_spacing", sep-F(1, 20))

    sn, cs = trigonometry()
    note("sine", sn)
    note("cosine", cs)
    norm = add(square(s), mul(square(A), square(D)))
    top = mul(mul(mul(point(4), k), square(A)), mul(D, delta))
    a = note("amplitude", div(top, mul(norm, sqrt_interval(norm))))
    d = (1-F(22, 7)**2/(2*312047**2), F(1))
    threshold = note("threshold", div(mul(a, sn), add(cs, d)))
    within("sharp", threshold, "1.4", 5)
    within("coarse", threshold, 1, 6)
    penalty = (1-d[0])/(cs[0]+d[0])
    note("relative", (F(0), penalty))
    test("relative", F("1e-10")-penalty, True)
    target = note("cross", div(point(F(1, 4)), square(cs)))
    within("cross", target, 2, "2.2")

    values = {int(r["n"]): (F(r["cost_low"]), F(r["cost_high"])) for r in read("bands")
              if r["type"] == "single"}
    assert set(values) == set(range(65))
    def wrap(n):
        j = floor(n*lam[0])
        assert j == floor(n*lam[1])
        return j
    def verdict(pair):
        return 1 if pair[0] > 0 else 0 if pair[1] <= 0 else -1

    for n in range(1, 64):
        change = sub(values[n+1], values[n])
        actual.append((n, wrap(n+1)-wrap(n), verdict(change),
                       verdict(expand(change, F(1, n)+F(1, n+1)))))
    for n in (4, 8, 16, 32):
        group = actual[n-1:2*n-1]
        assert len(group) == n
        note(f"wrap_{n}", point(sum(r[1] for r in group)))
        for i, style in ((2, "raw"), (3, "noisy")):
            count = sum(r[i] == 1 for r in group)
            unknown = sum(r[i] < 0 for r in group)
            miss = sum(r[i] >= 0 and r[i] != r[1] for r in group)
            note(f"{style}_{n}", (F(count), F(count+unknown)))
            note(f"{style}_{n}_miss", point(miss))
            if n == 32:
                if i == 2:
                    test("resolved", 16-unknown)
                    test("miss", 4-miss, True)
                else:
                    test("noisy", unknown-16, True)

    solved, close = 0, 0
    for n in (1, 13, 25, 37, 49, 53):
        y = median_ratio([values[i] for i in range(n, n+12)])
        bounds = ("", "") if y is None else enclosed(y)
        inside = y is not None and abs_range(sub(y, target))[1] <= F(".05")
        overlap = y is None or max(y[0], target[0]) <= min(y[1], target[1])
        robust.append(("actual", n, "", "", "", *bounds, int(overlap), int(inside)))
        solved += y is not None
        close += inside
    test("finite", solved)
    test("none_close", -close, True)
    success, fails = [], []
    for u in (F(3, 8), F(1)):
        origins = ("-1", "0", "1", "node0", "node4", "node8") if u != 1 else ("node0",)
        for origin in origins:
            cs = list(seq(u, origin))
            if u == 1:
                assert [j for j, c in enumerate(cs) if c is None] == [0, 4, 8]
                assert (1+u*u)/(4*u*u) == F(1, 2)
            else:
                assert cs.count(None) == int(origin.startswith("node"))
                assert (1+u*u)/(4*u*u) == F(73, 36)
            modes = ("missing", "large") if None in cs and u != 1 else ("missing",)
            for n in (256, 4096, 65536):
                for noise in (0, 1):
                    for code in modes:
                        seqdata = []
                        for j, c in enumerate(cs):
                            if c is None:
                                seqdata.append(None if code == "missing" else point(10**6))
                            else:
                                seqdata.append(point(F(1, 3)+3*c/(n+j)+F(noise*(-1)**j, (n+j)**2)))
                        value = median_ratio(seqdata)
                        assert value is not None and value[0] == value[1]
                        gap = abs(value[0]-(1+u*u)/(4*u*u))
                        if u == 1:
                            fails.append(gap)
                        else:
                            success.append(F(100, n)-gap)
                        label = code if None in cs else "plain"
                        robust.append((u, n, origin, noise, label, *enclosed(value),
                                       int(gap == 0), int(gap < F(100, n))))
    test("synthetic", min(success))
    test("aliased", min(fails))
    write("constants", "item lower upper", constants)
    write("controls", "test lower upper passed", controls)
    write("actual", "n wrap raw noisy", actual)
    write("robust", "model start origin noise code lower upper overlap close", robust)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
