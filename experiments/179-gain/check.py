"""Independent complex interpolation and gain checks for experiment 179."""
import argparse
import csv
from fractions import Fraction
from math import gcd, isclose, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
T = .16/1.00075
A = 1-2*T
C = 1-4*T+6*T*T
EPS = 1e-5


def rows(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def near(x, y, tolerance=1e-10):
    assert isclose(float(x), y, rel_tol=0., abs_tol=tolerance), (x, y)


def setup(n, k):
    angle = 2*pi*k/n
    # Null polynomial in the shifted frame, multiplied by z^2.
    roots = np.exp(1j*angle*(np.arange(4)-1.5))
    coeffs = np.poly(roots)
    h = coeffs/coeffs[2]
    assert abs(h.imag).max() < 1e-12
    d, e = C*h[1].real/(T*A), C*h[0].real/T**2
    return angle, d, e


def candidates(angles, k, gain):
    n = len(angles)
    up = angles[:, None]+2*pi*k*np.arange(5)/n
    inc = np.exp(1j*up)
    # Distinct implementation using the original site as the local frame.
    return gain*abs(A+T*(inc+np.roll(inc.conjugate(), 1, axis=0)))**2


def profiles(n, name):
    if name not in ("X", "Y"):
        theta = 2*pi*np.arange(n)/n
        phase = int(name)*theta+np.cos(2*theta)*.2
        return np.roll(phase, -1)-phase, 1.4
    t, d, e = setup(n, n//5)
    phi = np.arccos(d/(1+e))
    if name == "X":
        return (-1.)**np.arange(n)*phi-1.5*t, 1.
    return pi*(np.arange(n) % 2)-1.5*t, (e-1)/(e+1)


def interpolate(data, k):
    n = len(data)
    t, d, e = setup(n, k)
    modes = np.asarray([-2, -1, 1, 2])
    matrix = np.exp(1j*np.outer((np.arange(4)-1.5)*t, modes))
    cf = data[:, :4]@np.linalg.inv(matrix).T
    first, second = cf[:, 2]/(A*T), cf[:, 3]/(T*T)
    c = second[0]
    gains = np.roots([e*e-1, 2*e*c.real, abs(c)**2])
    result = []
    for val in sorted(gains, key=lambda value: value.real):
        if abs(val.imag) > EPS or val.real <= 0:
            continue
        g = val.real
        total, prod = d+first/g, e+second/g
        if np.max(abs(abs(prod)-1)) > EPS:
            continue
        # Get both incident directions as roots of a companion matrix.
        mat = np.zeros((n, 2, 2), dtype=complex)
        mat[:, 0, 0] = total
        mat[:, 1, 0] = 1
        mat[:, 0, 1] = -prod
        z = np.linalg.eigvals(mat)
        if np.max(abs(abs(z)-1)) > EPS:
            continue
        if np.min(abs(z*np.exp(-1.5j*t)+1)) < EPS:
            continue
        for first_site in z[0]:
            edges = [first_site]
            for i in range(1, n):
                x = prod[i]/edges[-1]
                if np.min(abs(z[i]-x)) > EPS or abs(total[i]-x-edges[-1]) > EPS:
                    break
                edges.append(x)
            if len(edges) < n or abs(total[0]-edges[0]-edges[-1]) > EPS:
                continue
            if abs(np.prod(edges)-(-1)**k) > EPS:
                continue
            m = round(np.angle(np.asarray(edges)*np.exp(-1.5j*t)).sum()/(2*pi))
            if all(abs(g-g0) > EPS or m != m0 for g0, m0 in result):
                result.append((float(g), m))
    return result


def permitted(n):
    return n % 20 in (0, 4, 12)


def step(n, name):
    base = n//5
    return base if name == "original" else base-1+(base % 2)


def controls():
    tau = Fraction(16, 100)/Fraction(4003, 4000)
    a = 1-2*tau
    assert tau == Fraction(640, 4003) and (a/tau)**2+2 > 18 and 4*tau < a
    assert not permitted(576)
    required = {(n, m) for n in range(5, 258) for m in ("original", "odd")}
    for row in rows("controls"):
        n, spacing = int(row["n"]), row["spacing"]
        required.remove((n, spacing))
        k = step(n, spacing)
        assert k == int(row["k"]) and 1 <= k <= n//5
        order = n//gcd(k, n)
        assert order >= 5 and order == int(row["order"])
        t, d, e = setup(n, k)
        matrix = np.exp(1j*t*np.outer(np.arange(4), [-2, -1, 1, 2]))
        near(row["condition"], np.linalg.cond(matrix), 1e-8)
        near(row["residual"], 0, 1e-12)
        near(row["e"], e)
        near(row["r"], d/(1+e))
        roots = np.exp(2j*pi*np.arange(n)/n)
        near(row["factor"], np.max(abs((1+2*roots.real)*2*roots.real)))
        near(row["factor"], 6.)
        assert e > 3 and -1 < d/(1+e) < 0
        assert int(row["closed"]) == (spacing == "original" and permitted(n))
    assert not required


def pairs():
    expected = {n for n in range(5, 258) if permitted(n)}
    for item in rows("pairs"):
        n, k = int(item["n"]), int(item["k"])
        expected.remove(n)
        assert k == n//5
        x, _ = profiles(n, "X")
        y, s = profiles(n, "Y")
        near(item["ratio"], s)
        for v, label, m in ((x, "x", n//2-3*k//2), (y, "y", n//4-3*k//2)):
            restored = np.exp(1j*v)
            assert abs(np.prod(restored)-1) < 1e-10 and min(abs(restored+1)) > 1e-5
            near(item[label], m)
            near(np.angle(restored).sum()/(2*pi), m)
        p, q = candidates(x, k, 1.), candidates(y, k, s)
        gap = abs(p-q)
        near(item["four"], np.max(gap[:, :4]))
        near(item["fifth"], np.max(gap[:, 4]))
        near(item["equal"], np.max(abs(p[:, :4]-q[:, :4]/s)))
        delta = candidates(x, k-1, 1.)-candidates(y, k-1, s)
        near(item["odd"], np.max(abs(delta[:, :4])))
    assert not expected


def tests(full):
    needed = {(n, step_name, name) for n in range(5, 258) for step_name in ("odd", "original")
              for name in (("-1", "0", "1", "X", "Y") if permitted(n) else ("-1", "0", "1"))}
    misses = []
    for record in rows("tests"):
        n, spacing, name = int(record["n"]), record["spacing"], record["input"]
        needed.remove((n, spacing, name))
        k = step(n, spacing)
        angles, gain = profiles(n, name)
        near(record["k"], k)
        near(record["gain"], gain)
        got = [(float(a), int(b)) for a, b in (entry.split(",") for entry in record["answers"].split())]
        assert len(got) == int(record["count"])
        if full:
            replay = interpolate(candidates(angles, k, gain), k)
            assert len(replay) == len(got), (record, replay)
            for (a, w), (b, x) in zip(sorted(got), sorted(replay), strict=True):
                near(a, b, EPS)
                assert w == x
        expected = [(gain, round(np.angle(np.exp(1j*angles)).sum()/(2*pi)))]
        if name in ("X", "Y") and spacing == "original":
            expected = [(1., n//2-3*k//2), (profiles(n, "Y")[1], n//4-3*k//2)]
        if len(expected) != len(got) or any(
                abs(g-h) > EPS or a != b for (g, a), (h, b) in zip(sorted(expected), sorted(got))):
            misses.append((n, spacing, name, got))
    assert not needed
    return misses


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    controls()
    pairs()
    bad = tests(args.replay)
    if args.details:
        records = rows("pairs")
        print("pairs", len(records), "largest indistinguishable difference", max(float(r["four"]) for r in records))
        for field in ("fifth", "odd", "equal"):
            print(field, "minimum separation", min(float(r[field]) for r in records))
        print("tests", len(rows("tests")), "misses", len(bad), bad[:10])
    print("179", "full replay" if args.replay else "conditional audit", "passed")
