"""232. Overlap bounds and rare phase tests in sparse lists."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import ceil, gcd, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "adjoint": "221-adjoint/bounds.csv", "terms": "226-restricted/controls.csv",
    "response": "230-resonance/bounds.csv", "shifts": "189-perturb/shifts.csv",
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


WINDOWS = ((F(-1, 2), F(1, 2)), (F(-1, 7), F(5, 7)),
           (F(-5, 4), F(-1, 4)), (F(1, 7), F(1, 3)))


def arcs(n, window):
    a, b = window
    assert -n < 2*a < 2*b < n
    pieces = []
    for j in range(n):
        x = (F(j, n)+a/n**2) % 1
        y = x+(b-a)/n**2
        pieces.append((x, min(y, F(1))))
        if y > 1:
            pieces.append((F(0), y-1))
    pieces.sort()
    assert all(x[1] <= y[0] for x, y in zip(pieces, pieces[1:]))
    assert sum(y-x for x, y in pieces) == (b-a)/n
    return pieces


def intersection(x, y):
    i, j, result = 0, 0, F(0)
    while i < len(x) and j < len(y):
        a, b = x[i]
        c, d = y[j]
        result += max(0, min(b, d)-max(a, c))
        i += b <= d
        j += d <= b
    return result


def run():
    constants, controls, rates, covariances = [], [], [], []
    def note(key, v):
        constants.append((key, *enclosed(v)))
        return v
    def test(key, margin, allow_zero=False):
        controls.append((key, *enclosed(point(margin)), int(margin >= 0 if allow_zero else margin > 0)))
    def inside(key, v, low, high):
        test(key, min(v[0]-F(low), F(high)-v[1]))
    def overlap(key, x, y):
        test(key, min(x[1], y[1])-max(x[0], y[0]), True)
    def coefficients(tag):
        return {r["test" if tag == "terms" else "item"]: (F(r["lower"]), F(r["upper"]))
                for r in read(tag)}

    shift, = [row for row in read("shifts") if row["power"] == "44" and row["input"] == "sin"]
    assert shift["passed"] == "1"
    dt = note("time", expand(point(shift["center"]), F(shift["radius"])))
    inside("time", dt, "-2.22", "-2.20")
    dl = note("phase", div(dt, mul(point(4), PI)))
    inside("phase", dl, "-.177", "-.175")
    lam = note("lambda", div(T, mul(point(4), PI)))
    odd = 2*floor((lam[0]*2**40+1)/2)+1
    assert odd % 2 and F(odd-2, 2**40) <= lam[0] < F(odd, 2**40)
    note("dyadic", point(F(odd, 2**40)))
    test("dyadic_inside", lam[1]-F(odd, 2**40))
    assert F(odd, 2**40).denominator == 2**40
    test("dyadic_order", F(odd, 2**40).denominator.bit_length()-2)

    src, priors = coefficients("response"), coefficients("adjoint")
    b1, b2, i1, i2 = [src[k] for k in ("b1", "b2", "i1", "i2")]
    star = coefficients("terms")["gamma_star"]
    k, norm, s = [priors[q] for q in ("numerator", "norm_B", "S0")]
    generic = note("G", div(i1, b1))
    beta = note("beta", div(b2, b1))
    delta = note("delta", div(sub(i2, mul(generic, b2)), b1))
    d = note("D", sub(star, generic))
    inside("D", d, "2.9", "3.1")
    inside("beta", beta, "4.2", "4.4")
    inside("delta", delta, 5, 17)
    test("positive", min(v[0] for v in (b1, b2, delta, d, s, k, norm)))
    assert min(s[0], norm[0], delta[0], d[0]) > 0

    def cost(gap):
        return div(k, sqrt_interval(add(square(s), square(mul(norm, gap)))))
    C = note("C", div(k, s))
    Lg = note("Lg", cost(d))
    node = note("H0", cost(sub(div(i2, b2), star)))
    overlap("G_match", generic, src["generic_ratio"])
    overlap("C_match", C, priors["C0"])
    overlap("Lg_match", Lg, src["generic_cost"])
    overlap("H0_match", node, src["near_cost"])
    test("reversal", node[0]-Lg[1])

    ratio = {}
    for j in (10, 5, 2, 1):
        t = F(1, j)
        side = "below" if t < Lg[0] else "above"
        test(f"level_{j}", min(C[0]-t, max(Lg[0]-t, t-Lg[1])))
        y = div(sqrt_interval(sub(square(mul(k, point(j))), square(s))), norm)
        ratio[j] = div(y, abs_range(sub(square(y), square(d))))
        scaled = mul(ratio[j], div(point(8), PI))
        rate = mul(scaled, delta)
        rates.append((t, side, *enclosed(y), *enclosed(scaled), *enclosed(rate)))
        if j == 10:
            inside("low_rate", rate, 1, 5)
    inside("low_ratio", div(ratio[5], ratio[10]), "2.6", "3.1")
    inside("high_ratio", div(ratio[2], ratio[1]), "6.5", "8.5")
    test("cross", ratio[2][0]-ratio[5][1])

    primes = [n for n in range(3, 98, 2) if all(n % v for v in range(2, isqrt(n)+1))]
    assert len(primes) == 24
    def record(label, idx, n, m, length, arcdata):
        joint = intersection(arcdata[n], arcdata[m])
        cov = joint-length**2/(n*m)
        bound = 2*gcd(n, m)*length/m**2
        covariances.append((label, idx, n, m, joint, cov, bound))
        return joint, cov, bound

    for idx, window in enumerate(WINDOWS):
        length = window[1]-window[0]
        half = {p: arcs(p, (window[0]/2, window[1]/2)) for p in primes}
        for coef, label in ((1, "odd"), (2, "twice")):
            key = f"{label}_{idx}_"
            group = [coef*p for p in primes]
            arcdata = {n: arcs(n, window) for n in group}
            mean = sum(length/n for n in group)
            var = sum((length/n)*(1-length/n) for n in group)
            differences, slack, rescale = [], [], []
            for n, m in combinations(group, 2):
                joint, cov, bound = record(label, idx, n, m, length, arcdata)
                var += 2*cov
                differences.append(abs(cov))
                slack.append(bound-abs(cov))
                if coef == 2:
                    rescale.append(abs(joint-intersection(half[n//2], half[m//2])))
            note(key+"mean", point(mean))
            note(key+"variance", point(var))
            test(key+"positive", var)
            test(key+"upper", (1+4*coef)*mean-var, True)
            test(key+"dependence", max(differences))
            test(key+"covariance", min(slack), True)
            if rescale:
                test(key+"rescale", -max(rescale), True)

    for n in (5, 11, 23):
        x = {i: arcs(i, WINDOWS[0]) for i in (n, 2*n)}
        _, cov, bound = record("shared", 0, n, 2*n, F(1), x)
        test(f"shared_{n}", min(abs(cov)-bound/n, bound-abs(cov)))
    write("constants", "item lower upper", constants)
    write("rates", "t side Y_lo Y_hi scaled_lo scaled_hi R_lo R_hi", rates)
    write("covariance", "family window n m joint covariance bound", covariances)
    write("controls", "test lower upper passed", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
