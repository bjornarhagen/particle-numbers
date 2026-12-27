"""245. Gap patterns, endpoint return, and four exact synthetic matches."""
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "scales": "232-subsequences/constants.csv", "ordinal": "236-ordinal/constants.csv",
}
SCALE = 1 << 80
PI = F("3.14"), F(22, 7)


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


def inputs(name):
    return {r["item"]: (F(r["lower"]), F(r["upper"])) for r in read(name)}


def ordinary(v, start, n):
    t = [None, v]
    for _ in range(3):
        t.append((v*t[-1]-1)/(v+t[-1]))
    return [None if j == start else
            F(1, 3)+(1 if j > start else -1)*F(9, 4)*t[abs(j-start)]/(n+j)
            for j in range(5)]


def align(n, p, q):
    x, y = ordinary(p, 0, n), ordinary(q, 3, n)
    a, b = x[1]-x[2], y[1]-y[2]
    if not a or not b:
        return [None]*15, [F(-1)]*5
    scale = a/b
    offset = x[2]-scale*y[2]
    left = offset+scale*y[0]-F(1, 3)
    right = ((x[3]-offset)/scale-F(1, 3))/2
    x[0] = F(1, 3)+left
    y[3] = F(1, 3)+2*right
    extra = (x[4]-x[2])/a-(y[4]-y[2])/b
    raw = max(abs(r-s) for r, s in zip(x[:4], y[:4]))
    matched = all(r == offset+scale*s for r, s in zip(x[:4], y[:4]))
    return [offset, scale, left, right, *x, *y, extra], [
        scale, F(1, 4)-max(abs(left), abs(right)), F(matched), raw, extra-F(1, 10)]


def run():
    constants, checks, rows = [], [], []

    def note(name, x):
        constants.append((name, *enclosed(x)))
        return x

    def test(name, x, weak=False):
        checks.append((name, *enclosed(point(x)), int(x >= 0 if weak else x > 0)))

    angle, coeff = inputs("ordinal"), inputs("scales")
    s, c, amp = [angle[k] for k in ("sine", "cosine", "amplitude")]
    lam, beta, delta, d = [coeff[k] for k in ("lambda", "beta", "delta", "D")]
    test("branch", min(lam[0]-F(".387"), F(".388")-lam[1]))
    separation = min(min(m*lam[0]-floor(m*lam[0]), 1+floor(m*lam[0])-m*lam[1])
                     for m in range(1, 5))
    note("spacing", point(separation))
    test("spacing", separation-F(1, 10))
    test("positive", min(amp[0], d[0], delta[0]))
    width = note("half_width", div(delta, times(2, d)))
    test("room", width[0]-F(1, 2))
    root = note("return", sub(width, beta))
    pole = note("pole", times(-1, beta))
    for key, x in (("second_root", root), ("pole", pole)):
        y = angle[key]
        test(key, min(x[1], y[1])-max(x[0], y[0]), True)
    test("separate", root[0]-F(1, 4)-pole[1])
    shift = note("phase_shift", sub(point(1), times(3, lam)))
    test("negative", -shift[1])

    sin2 = times(2, mul(s, c))
    cos2 = sub(times(2, square(c)), point(1))
    sin3 = mul(s, sub(times(4, square(c)), point(1)))
    cos3 = mul(c, sub(times(4, square(c)), point(3)))
    sin4 = times(2, mul(sin2, cos2))
    sins = {m: note(f"sin{m}", x) for m, x in enumerate((s, sin2, sin3, sin4), 1)}
    test("sines", min(s[0], sin2[0], -sin3[1], -sin4[1]))
    t1, t2, t3 = div(c, s), div(cos2, sin2), div(cos3, sin3)
    fifth = note("fifth", div(sub(div(point(-1), sin4), times(2, t1)), sub(t1, t2)))
    test("fifth", fifth[0]-F(".15"))
    upper = []
    for gaps in ("111", "112", "121", "211"):
        i, j, k = map(int, gaps)
        factors = [sins[m] for m in (i, k, i+j, j+k)]
        a, b, f, g = factors
        ratio = note(f"ratio_{gaps}", div(mul(a, b), mul(f, g)))
        test(f"sign_{gaps}", ratio[0] if i == k else -ratio[1])
        if gaps == "111":
            slope = times(2, mul(PI, div(s, c)))
        else:
            slope = times(j, mul(PI, abs_range(sub(t1, times(3, t3)))))
        note(f"slope_{gaps}", slope)
        test(f"slope_{gaps}", slope[0])
        noise = note(f"noise_{gaps}", add(*(div(point(2), abs_range(x)) for x in factors)))
        limit = note(f"limit_{gaps}", div(times(2, noise), mul(amp, slope)))
        test(f"safe_{gaps}", F(".8")-limit[1])
        upper.append(limit[1])
    test("twice", 2*max(upper)-1)

    for n in (4096, 2**24):
        for code, (p, q) in enumerate(product((F(1, 3), F(3, 8)), repeat=2)):
            results, margins = align(n, p, q)
            rows.append([n, p, q, *results])
            for label, x in zip(("scale", "inside", "match", "raw", "extra"), margins):
                test(f"{label}_{n}_{code}", x)
    write("constants", "item lower upper", constants)
    write("controls", "test lower upper passed", checks)
    write("aliases", "N cotA cotB offset scale wA wB A0 A1 A2 A3 A4 B0 B1 B2 B3 B4 extra", rows)
    print("245 misses:", [key for key, _, _, ok in checks if not ok])


if __name__ == "__main__":
    run()
