"""Independent rotation classes, local counts and direct high-precision Fourier sums."""
from collections import Counter
import csv
from decimal import Decimal, localcontext
from math import gcd, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIMES = {3, 5, 7, 11, 13, 17, 19}
DEPTHS = ("exact", "8", "12", "16", "24", "32")


def read(name, fields):
    rows = {}
    with (HERE/(name+".csv")).open() as f:
        for r in csv.DictReader(f):
            key = (int(r["n"]), *(r[x] for x in fields))
            assert key not in rows
            rows[key] = r
    return rows


def masks(n):
    # Extend a prefix by repeating its period, or increasing the next bit.
    # A closed rotation class has a period dividing the ring size.
    def extend(t, period):
        if t > n:
            if n % period == 0 and period != 1:
                yield bits[1:]
            return
        bits[t] = bits[t-period]
        yield from extend(t+1, period)
        if not bits[t-period]:
            bits[t] = 1
            yield from extend(t+1, t)

    bits = [0]*(n+1)
    x = np.array(list(extend(1, 1)), np.uint8)
    assert len(x)+2 == sum(2**gcd(n, j) for j in range(n))//n
    return x


def compare(table, key, counts):
    row = table.pop(key)
    actual = sum(counts), len(counts), sum(v == 1 for v in counts), max(counts)
    assert actual == tuple(int(row[k]) for k in ("classes", "distinct", "singletons", "largest")), key
    return actual


def windows(n, x, groups, data):
    shifts = [np.roll(x, -k, axis=1) for k in range(n)]
    pair = np.stack([np.sum(x*y, axis=1, dtype=np.uint8) for y in shifts], axis=1)
    widths = []
    cols = []
    for b in range(2*n//3+1):
        # Build a direct three-point correlation from the binary slot arrays.
        for a in range(b+1):
            cols.append(np.einsum("ij,ij,ij->i", x, shifts[a], shifts[b]))
        arr = np.stack(cols, axis=1)
        for name, use in groups.items():
            vals = Counter(map(bytes, arr[use])).values()
            sizes = compare(data, (n, name, str(b)), vals)
            if name == "all":
                widths.append(sizes[1])
    for name, use in groups.items():
        vals = Counter(map(bytes, pair[use])).values()
        compare(data, (n, name, "pairs"), vals)
    assert sorted(widths) == widths
    if n >= 6:
        assert widths.index(widths[-1]) == 2*n//3-1
    assert (widths[-1] == len(x)) == (n % 2 == 1 or n <= 10)


def roots(n, unit):
    # Approximate the first root once, then generate the rest by complex products.
    with localcontext() as ctx:
        ctx.prec = 68
        t = -2*Decimal("3.1415926535897932384626433832795028841971693993751058209749445923078164")/n
        a, b = c, s = Decimal(1), t
        for j in range(2, 90, 2):
            c = -c*t*t/(j*(j-1))
            s = -s*t*t/(j*(j+1))
            a, b = a+c, b+s
        y, z = Decimal(1), Decimal(0)
        basis = []
        for _ in range(n):
            basis.append((round(unit*y), round(unit*z)))
            y, z = y*a-z*b, z*a+y*b
        assert abs(y-1)+abs(z) < Decimal("1e-63")
        return np.array(basis, dtype=object), round(unit/Decimal(2).sqrt())


def projections(n, x):
    # No cyclotomic reductions in this cross-check. Evaluate F directly.
    unit = 10**42
    weights, w = roots(n, unit)
    a, b, c, d = (x @ np.column_stack([weights, weights[2*np.arange(n) % n]])).T
    u, v = a*a-b*b, 2*a*b
    re, im = u*c+v*d, v*c-u*d
    return ((re+im)*w//unit, re, im), (unit*n)**3


def precision(n, x, groups, data):
    readings, den = projections(n, x)
    # Independently group at 23 decimal places. Check numerical ties are
    # within 10^-35 and true gaps between groups exceed 10^-22.
    for vals in readings:
        diffs = np.diff(np.sort(vals))
        assert np.all((diffs*10**35 < den) | (diffs*10**22 > den))

    def labels(v, bits):
        if bits == "exact":
            return (v*10**23+den//2)//den
        # Round values extremely close to a dyadic edge to the edge.
        step = 2**int(bits)
        return np.minimum(step-1, step//2 + (4*v*step+den//10**30)//den)

    nearest = {}
    for name, use in groups.items():
        s, u, v = (y[use] for y in readings)
        for depth in DEPTHS:
            half = depth if depth == "exact" else str(int(depth)//2)
            rows = (("shifted", labels(s, depth)), ("plain", labels(u, depth)),
                    ("complex", zip(labels(u, half), labels(v, half), strict=True)))
            for channel, seq in rows:
                counts = Counter(seq).values()
                out = compare(data, (n, name, channel, depth), counts)
                if depth == "exact" and name == "all" and channel != "plain":
                    assert (out[0] == out[2]) == (n in PRIMES)
        if n in PRIMES and len(s) > 1:
            nearest[name] = np.diff(np.sort(s)).min()/den
            assert 0 < nearest[name] <= .25/(len(s)-1)
    return nearest


def pulse(x, row):
    # The .375 origin shift cancels when both transforms use sample indices.
    local = (np.arange(256)+.375)/256
    z = np.where(local <= .25, local/.25, (1-local)/.75)
    p = z**4*(35+z*(-84+z*(70-20*z)))
    u = np.kron(x, p)
    y = (u-u.mean())/u.std()
    pulse_spec = np.fft.fft(p, n=len(y))[1:3]/len(p)
    measured = np.fft.fft(y, norm="forward")[1:3]*u.std()/pulse_spec
    assert np.max(np.abs(measured-np.fft.fft(x, norm="forward")[1:3])) < 1e-13
    assert 0 <= float(row["calibration"]) < 1e-13
    np.testing.assert_allclose([float(row[k]) for k in ("gain", "p1", "p2")],
                               [1/u.std(), *abs(pulse_spec)], rtol=1e-12)


def examples(n, nearest, data):
    cases = [("closest", key) for key in nearest]
    if n not in PRIMES:
        cases.append(("composite", "all"))
    if n >= 6:
        cases.append(("mirror", "all"))
    if n == 13:
        cases.append(("launch89", "all"))
    for kind, group in cases:
        pair, values, masks01 = [], [], []
        for side in "AB":
            row = data.pop((n, kind, group, side))
            marks = list(map(int, row["mask"].split()))
            x = np.isin(np.arange(n), marks)
            assert np.flatnonzero(x).tolist() == marks and 0 < x.sum() < n
            if group == "half":
                assert x.sum() == n//2
            a, b = np.fft.fft(x, norm="forward")[1:3]
            value = a**2*b.conjugate()
            s = (value.real+value.imag)/sqrt(2)
            # Six samples alias the pure second-harmonic cube into the mean.
            six = s+(b**3*np.exp(3j*pi/4)).real/3
            np.testing.assert_allclose([float(row[k]) for k in ("re", "im", "s", "seven", "six")],
                                       [value.real, value.imag, s, s, six], atol=1e-13, rtol=0)
            if kind == "closest":
                assert abs(float(row["gap"])/nearest[group]-1) < 1e-11
            if kind == "launch89":
                assert marks == ([0, 1, 3, 9] if side == "A" else [0, 2, 5, 6])
                pulse(x, row)
            pair.append(marks)
            values.append(value)
            masks01.append(x)
        x, y = masks01
        assert not any(np.array_equal(x, np.roll(y, k)) for k in range(n))
        if kind == "composite":
            assert x.sum() == y.sum() and abs(values[0]-values[1]) < 1e-13
        if kind == "closest":
            nums, den = projections(n, np.array(masks01, np.uint8))
            assert abs(abs(nums[0][1]-nums[0][0])/den/nearest[group]-1) < 1e-11
        if kind == "mirror":
            assert np.array_equal(x, y[-np.arange(n)])
            assert n-max(np.diff(pair[0]+[n])) == 2*n//3-1
            assert abs(values[0]-values[1].conjugate()) < 1e-13


def check():
    w = read("windows", ("group", "width"))
    r = read("resolution", ("group", "channel", "bits"))
    ex = read("examples", ("kind", "group", "which"))
    count = 0
    for n in range(3, 20):
        x = masks(n)
        count += len(x)
        groups = {"all": np.ones(len(x), bool), "half": x.sum(axis=1) == n//2}
        windows(n, x, groups, w)
        nearest = precision(n, x, groups, r)
        examples(n, nearest, ex)
    assert not w and not r and not ex
    print(f"97   Verified local and global measurements on {count} rotation classes.")


if __name__ == "__main__":
    check()
