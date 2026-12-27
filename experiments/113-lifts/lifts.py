"""First differences measured directly on the stretched rings."""
from collections import Counter
import csv
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
SCALES = [*range(1, 13), 15, 16, 17]


def points(mask, n):
    return {i for i in range(n) if mask >> i & 1}


def rings(case, d):
    if case in ("original", "before", "after"):
        n, cap = 12, 2
        x, y = points(359, n), points(467, n)
        if case == "before":
            x, y = set(range(n))-x, set(range(n))-y
    elif case in ("square", "threshold"):
        n, cap = 16, 18
        x, y = {0, 2, 6, 7, 8}, {0, 2, 4, 7, 10}
    elif case == "golden":
        n, cap = 18, 18
        x, y = points(28217, n), points(28231, n)
    else:
        assert case == "mirror"
        n, cap = 27, 18
        x, y = {0, 1, 3}, {0, 2, 3}
    x, y = ({d*i for i in marks} for marks in (x, y))
    if case == "after":
        x, y = set(range(n*d))-x, set(range(n*d))-y
    return n*d, cap*d, x, y


def parity(n, cap, x, y, m):
    a, b = (sum(1 << i for i in marks) for marks in (x, y))
    mask = (1 << n)-1
    left = right = 0
    for w in range(cap+1):
        left = a | ((left << m) & mask) | (left >> (n-m))
        right = b | ((right << m) & mask) | (right >> (n-m))
        if (left ^ right).bit_count() % 2:
            return w
    return -1


def count_response(n, cap, x, y, m, increments):
    # Add the new oldest tap at all marked positions shifted by w*m.
    a, b = [0]*n, [0]*n
    gap = offset = 0
    for w in range(cap+1):
        for i in x:
            j = i+offset-n
            gap += increments[a[j]]
            a[j] += 1
        for i in y:
            j = i+offset-n
            gap -= increments[b[j]]
            b[j] += 1
        if gap:
            return w
        offset = (offset+m) % n
    return -1


def powers(k):
    # r²=1−r. Return integer coefficients of 1 and r in r^j.
    seq = []
    a, b = 1, 0
    for _ in range(k):
        seq.append((a, b))
        a, b = b, a-b
    return seq


def golden(n, cap, x, y, m, taps):
    # Maintain the exact cubic sum in Z[r]. A slot changes only when a
    # new nonzero tap arrives. Cache the old cube to avoid recomputing it.
    states = [(marks, sign, [(0, 0, 0, 0)]*n) for marks, sign in ((x, 1), (y, -1))]
    offset = first = second = 0
    for w, (u, v) in enumerate(taps):
        for marks, sign, values in states:
            for i in marks:
                j = i+offset-n
                a, b, c, e = values[j]
                a += u
                b += v
                aa, bb = a*a, b*b
                p = a*(aa+3*bb)-b*bb
                q = b*(3*aa+2*bb)-3*a*bb
                first += sign*(p-c)
                second += sign*(q-e)
                values[j] = a, b, p, q
        if first or second:
            return w
        offset = (offset+m) % n
    assert len(taps) == cap+1
    return -1


def curve(n, cap, x, y, m):
    # Base size n=18. A coefficient has at most n^3 contributions
    # through n taps, so ordinary integer digits recover the polynomial.
    assert cap == n
    a, b = ([int(i in marks) for i in range(n)] for marks in (x, y))
    s, t = [0]*n, [0]*n
    bits = (n**3).bit_length()
    for w in range(n):
        s = [a[i]+(s[i-m] << bits) for i in range(n)]
        t = [b[i]+(t[i-m] << bits) for i in range(n)]
        if sum(k**3 for k in s) != sum(k**3 for k in t):
            return w
    return -1


def summary(delays):
    return sum(w > 0 for w in delays), sum(w for w in delays if w > 0)


def lift(w, h):
    return h*w if w > 0 else -1


def run(case, delays, coefficients):
    base = []
    poly = []
    tests = SCALES
    if case == "golden":
        tests = [*range(1, 10), 12]
        original = rings(case, 1)
        poly = [curve(*original, m) for m in range(18)]
        gains = {h: [golden(*original, m, powers(18*h+1)[::h]) for m in range(18)]
                 for h in range(1, 8)}
        assert gains[7] == poly and poly[1] == 7 and gains[1][1] == -1
        assert all(gains[h][1] == 7 for h in range(2, 8))
    for d in tests:
        system = rings(case, d)
        n, cap, _, _ = system
        seed = n//d
        if case in ("square", "threshold", "mirror"):
            scores = [k**3 if case == "mirror" else k*k+(case == "threshold" and k >= 11)
                      for k in range(cap+2)]
            increments = [b-a for a, b in zip(scores, scores[1:])]
        if case == "golden":
            taps = powers(cap+1)
        profile, indices = Counter(), Counter()
        actual, scaled, entire = [], [], []
        for m in range(n):
            if case in ("original", "before", "after"):
                w = parity(*system, m)
            elif case == "golden":
                w = golden(*system, m, taps)
            else:
                w = count_response(*system, m, increments)
            if d == 1:
                base.append(w)
            g = gcd(m, d)
            h, u = d//g, m//g % seed
            ordinary = lift(base[u], h)
            complete = ""
            prediction = ordinary
            if case == "after" and h > 1:
                prediction = -1
            if case == "golden":
                complete = lift(poly[u], h)
                entire.append(complete)
                prediction = lift(gains.get(h, poly)[u], h)
            assert w == prediction and w != 0, (case, d, m, w, prediction)
            actual.append(w)
            scaled.append(ordinary)
            key = (w, ordinary, complete)
            profile[key] += 1
            indices[key] += m
        for key in sorted(profile):
            delays.writerow([case, d, *key, profile[key], indices[key]])
        c, total = summary(actual)
        curve_counts = summary(entire) if entire else ("", "")
        coefficients.writerow([case, d, n, cap, int(gcd(seed, d) == 1), c, total,
                               total+cap*(n-c), n, *summary(scaled), *curve_counts])
    print(case, "complete", flush=True)


def main():
    with (HERE/"delays.csv").open("w", newline="") as f, \
         (HERE/"coefficients.csv").open("w", newline="") as g:
        delays, coefficients = (csv.writer(out, lineterminator="\n") for out in (f, g))
        delays.writerow("case d delay scaled_delay curve_delay strides sum_of_strides".split())
        coefficients.writerow(("case d slots deadline coprime visible delay_sum wait_num wait_den "
                               "scaled_visible scaled_sum curve_visible curve_sum").split())
        for case in ("original", "before", "after", "square", "threshold", "mirror", "golden"):
            run(case, delays, coefficients)


if __name__ == "__main__":
    main()
