"""One-bit detectors and tapered sums of mean capped delays."""
from collections import Counter
import csv
from fractions import Fraction
from math import comb, gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
SCALES = [*range(1, 25), 27, 37, 54, 81, 137]
MAX_N = 2**17
PROBES = {2**i for i in range(18)} | {3**i for i in range(11)} | {137}
GRID = 10**28
X, Y = (0, 1, 6, 10, 12, 19), (0, 6, 7, 12, 16, 25)


def source():
    with (HERE/"controls107.csv").open() as f:
        return {int(row["d"]): row for row in csv.DictReader(f)
                if row["geometry"] == "stretched"}


def cases():
    for d in SCALES:
        x, y = [sum(1 << (d*i) for i in a) for a in (X, Y)]
        rules = range(16) if d <= 12 else (14,)
        yield "stretched", d, 27*d, x, y, 6*d+1, rules, range(27*d)
    for d in (2, 3):
        x, y = [sum(1 << (27*k+i) for k in range(d) for i in a) for a in (X, Y)]
        yield "tiled", d, 27*d, x, y, 6*d+1, (14,), range(27*d)
    yield "matched_gaps", 1, 12, 359, 467, 24, range(16), (1,)
    rows = ("000", "010", "110", "001", "011", "100", "101", "111")
    fixed = sum(1 << (9*i+j) for i, row in enumerate(rows)
                for j, bit in enumerate(row) if bit == "1")
    extra = sum(1 << (9*i+3) for i in (0, 2, 4, 6))
    yield "parity", 1, 72, fixed | extra, fixed | (extra << 9), 144, range(16), (1,)


def gates(rule, marks, mask):
    # On the whole ring, the next bit is A XOR (B AND incoming).
    a, b = [(marks if rule & (4 << v) else 0)
            | ((mask ^ marks) if rule & (1 << v) else 0) for v in (0, 1)]
    return a, a ^ b


def first(n, m, cap, left, right):
    xa, xb = left
    ya, yb = right
    x = y = 0
    other = n-m
    for w in range(cap+1):
        x = xa ^ (xb & ((x << m) | (x >> other)))
        y = ya ^ (yb & ((y << m) | (y >> other)))
        if (x ^ y).bit_count() % 2:
            return w
    return -1


def stretched_prediction(d, m, rule):
    if rule not in (1, 13, 14):
        return -1
    g = gcd(d, m)
    if (m//g) % 3 == 0:
        return -1
    u = pow(m//g, -1, 9)
    return (d//g)*{1: 6, 2: 4, 4: 3}[min(u, 9-u)] + (rule == 13)


def observe(reference):
    with (HERE/"controls.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow("geometry d n rule through delay strides sum_of_strides".split())
        for name, d, n, x, y, limit, rules, steps in cases():
            mask = (1 << n)-1
            for rule in rules:
                left, right = gates(rule, x, mask), gates(rule, y, mask)
                counts, sums = Counter(), Counter()
                for m in steps:
                    w = first(n, m, limit, left, right)
                    if name == "stretched":
                        assert w == stretched_prediction(d, m, rule), (d, m, rule, w)
                    if name == "tiled":
                        assert w == (stretched_prediction(1, m, 14) if d % 2 else -1)
                    if name == "matched_gaps":
                        assert w == -1
                    if name == "parity" and rule == 14:
                        assert w == 3
                    counts[w] += 1
                    sums[w] += m
                if name == "stretched" and rule == 14:
                    ref = reference[d]
                    assert n-counts[-1] == int(ref["visible"])
                    assert sum(w*k for w, k in counts.items() if w >= 0) == int(ref["delay_sum"])
                for w in sorted(counts):
                    out.writerow([name, d, n, rule, limit, w, counts[w], sums[w]])


def zeta(k):
    # Use the moments of a product of k uniform variables from PLAN.md.
    terms = 144
    s = Fraction()
    for j in range(terms):
        moment = sum(Fraction((-1)**i*comb(j, i), (i+1)**k) for i in range(j+1))
        assert 0 < moment <= 1
        s += moment / (1 << (j+1))
    factor = 1-Fraction(1, 1 << (k-1))
    return s/factor, (s+Fraction(1, 1 << terms))/factor


def sequence(limit):
    # phi(27h) is 18 phi(h) when 3 does not divide h, and 27 phi(h) otherwise.
    phi = list(range(limit+1))
    for p in range(2, limit+1):
        if phi[p] == p:
            for i in range(p, limit+1, p):
                phi[i] -= phi[i]//p
    counts, delays = [0]*(limit+1), [0]*(limit+1)
    for h in range(1, limit+1):
        phi[h] *= 18 if h % 3 else 27
        add = 13*h*phi[h]//3
        for i in range(h, limit+1, h):
            counts[i] += phi[h]
            delays[i] += add
    for d in range(1, limit+1):
        wait = delays[d]+6*d*(27*d-counts[d])
        yield d, wait, counts[d], counts[d]-phi[d]//3


def rounded(low, high=None):
    scale = 10**12
    value = round(low*scale)
    if high is not None:
        assert low <= high and round(high*scale) == value
    a, b = divmod(abs(value), scale)
    return ("-" if value < 0 else "")+f"{a}.{b:012d}"


def taper(moments, n, scale=1):
    a, b, c = moments
    return Fraction(n*n*a-2*n*b+c, n*n*scale)


def means(reference):
    z2, z3 = zeta(2), zeta(3)
    c = [Fraction(1, 8)+13*z3[i]/(48*z2[1-i]) for i in (0, 1)]
    full = Fraction(27, 16)
    short = [full-Fraction(9, 16)/v for v in z2]
    moments = [[0, 0, 0] for _ in range(4)]
    with (HERE/"means.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("N wait_num wait_den tapered tapered_error plain_error count_error "
                      "short_error bias_error tiled_error").split())
        for n, numerator, visible, cut in sequence(MAX_N):
            if n in reference:
                ref = reference[n]
                assert [numerator, visible, cut] == [int(ref[k]) for k in ("wait_num", "visible", "cut")]
            vals = [GRID*numerator//(27*n), visible, cut, 18*n+26]
            for group, value in zip(moments, vals, strict=True):
                group[0] += value
                group[1] += n*value
                group[2] += n*n*value
            if n not in PROBES:
                continue
            error = Fraction(n, GRID)
            raw = Fraction(moments[0][0], GRID)
            s = taper(moments[0], n, GRID)
            v = taper(moments[1], n)
            u = taper(moments[2], n)
            tiled = taper(moments[3], n, 9)
            one = Fraction((n-1)*(2*n-1), 6*n)
            lo, hi = s-c[1]*n*n, s+error-c[0]*n*n
            out.writerow([n, numerator, 27*n, rounded(s, s+error), rounded(lo, hi),
                          rounded(raw-6*c[1]*n*n, raw+error-6*c[0]*n*n),
                          rounded(v-full*n*n), rounded(u-short[1]*n*n, u-short[0]*n*n),
                          rounded(lo+one, hi+one), rounded(tiled-Fraction(n*n, 6))])


if __name__ == "__main__":
    reference = source()
    assert sorted(reference) == SCALES
    observe(reference)
    print("109  Detector tests complete", flush=True)
    means(reference)
    print("109  Calculated weighted sums through", MAX_N)
