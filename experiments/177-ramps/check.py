"""Independent reconstruction with a real trigonometric interpolation and edge checks."""
import argparse
import csv
from math import asin, ceil, isclose, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TAU = 640/4003
A = 1-2*TAU


def rows(name, earlier=False):
    path = HERE/(name+".csv")
    if earlier and not path.exists():
        path = HERE.parent/"160-binary"/path.name.replace("160.", ".")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def near(x, y, tol=1e-8):
    assert isclose(float(x), y, rel_tol=0, abs_tol=tol), (x, y, tol)


def prior():
    mask, = [r for r in rows("masks", True) if r["case"] == "156" and r["N"] == "72"]
    for m in (1, 2):
        history, = [r for r in rows("trials160", True) if
                    (r["case"], r["N"], r["label"], r["M"]) == ("156", "72", "forward", str(m))]
        n = 576*m
        z = (2*np.arange(n) % 16+1)/8
        p = np.minimum(z, 2-z)
        pulse = 10*p**3-15*p**4+6*p**5
        bits = np.array([int(a) for a in mask["forward"]])
        h = 8*pi/n
        ticks = ceil(48/h)
        step = 24/ticks
        g = step/4
        jump = 1j*step*(1+g)*(27*pulse*bits[np.arange(n)//(8*m)]-3)
        u = np.ones(n, complex)
        for _ in range(ticks):
            lap = np.roll(u, -1)+np.roll(u, 1)-2*u
            jump = ((1-g)*jump+step**2*(lap/h**2+u-u*(u.real**2+u.imag**2)))/(1+g)
            u += jump
        w = round(np.angle(u*np.roll(u, 1).conjugate()).sum()/(2*pi))
        d = np.roll(u, -1)-u
        mask_in = ((d.conj()*u).real < 0) & ((d.conj()*(u+d)).real > 0)
        chord = (abs((u[mask_in].conj()*d[mask_in]).imag)/abs(d[mask_in])).min(initial=np.inf)
        radius = min(chord, abs(u).min())
        near(history["radius"], radius, 1e-7)
        near(history["winding"], w)
        yield n, (u, w, radius)


def continuum():
    q = .25
    y = np.arange(1024)*2*pi/1024
    r, dr = 1+np.cos(3*y)/5, -9*q*q*np.cos(3*y)/5
    left = {(m, s) for m in (0, -1, 1, -3, 3, -137, 137) for s in (-2, -.99, 0, .99, 2)}
    for item in rows("continuum"):
        m, s = int(item["m"]), float(item["scale"])
        left.remove((m, s))
        eps = s*q*q*.8
        near(item["signed_error"], eps)
        base = dr+r*((np.cos(3*y)/7)**2+1-r*r)-np.sin(y)/10
        diff = []
        for f in (1, np.cos(y), -np.sin(y)):
            vals = [base-r*q*q*(m+2*np.cos(2*y)+sign*f)**2 for sign in (-1, 1)]
            diff.append(vals[0]-vals[1])
        a = np.mean((diff[0]+2*eps)/r)/(4*q*q)
        near(item["read"], a)
        near(a, m+eps*np.mean(1/r)/(2*q*q))
        near(item["rounded"], round(a))
        if s == 0:
            b = np.mean((diff[1]*np.cos(y)-diff[2]*np.sin(y))/r)/(4*q*q)
            near(item["four"], b)
            near(b, m)
        else:
            assert not item["four"]
    assert not left


def profile(name, n, m):
    t = np.arange(n)*2*pi/n
    if name == "twist":
        return np.exp(1j*m*t)
    if name == "variable":
        return (1+.2*np.cos(3*t))*np.exp(1j*(m*t+np.sin(2*t)))
    assert name == "alternating"
    edges = (-1.)**np.arange(n)*np.exp(-2j*pi*m/n)
    return np.cumprod(np.roll(edges, 1))


def measure(u, count, shift=1):
    # Work with the two relative phases incident to a given site.
    theta = np.angle(u)
    left = np.roll(theta, 1)-theta
    right = np.roll(theta, -1)-theta
    angle = shift*2*pi*(len(u)//5)*np.arange(count)[:, None]/len(u)
    x = A+TAU*(np.cos(left-angle)+np.cos(right+angle))
    y = TAU*(np.sin(left-angle)+np.sin(right+angle))
    return x*x+y*y


def decode(data, eps=0., scale=False):
    count, n = data.shape
    t = 2*pi*(n//5)*np.arange(count)/n
    matrix = [2*np.cos(t), -2*np.sin(t), 2*np.cos(2*t), -2*np.sin(2*t)]
    dc = A*A+2*TAU*TAU
    if count == 5:
        matrix.append(np.ones(count))
    else:
        data = data-dc
    inv = np.linalg.solve(np.array(matrix).T, np.eye(count))
    coeffs = inv@data
    gain = np.mean(coeffs[4])/dc if scale else 1.
    first = (coeffs[0]+1j*coeffs[1])/gain
    second = (coeffs[2]+1j*coeffs[3])/gain
    companion = np.zeros((n, 2, 2), complex)
    companion[:, 0, 1] = -second/TAU**2
    companion[:, 1, 0] = 1
    companion[:, 1, 1] = first/(A*TAU)
    z = np.linalg.eigvals(companion)
    w = np.arctan2(z.imag, z.real).sum()/(4*pi)
    s = eps*np.hypot(inv[0], inv[1]).sum()/(A*TAU)
    p = eps*np.hypot(inv[2], inv[3]).sum()/TAU**2
    radii = np.sqrt(p+s*np.maximum(abs(z).max(axis=1), 1))
    dist = np.hypot(np.maximum(z.real, 0.), z.imag)
    margin = np.min(dist.min(axis=1)-radii)
    bound = n*asin(p)/(4*pi)
    return w, radii.max(), margin, bound, gain, first, second


def compare(item, result, truth):
    if result is not None:
        value, worst, gap, bound = result[:4]
        near(item["read"], value, 2e-6)
        near(item["worst_radius"], worst, 2e-6)
        near(item["margin"], gap, 2e-6)
        near(item["bound"], bound)
        assert round(value) == int(item["rounded"]), (item, value)
    else:
        value, worst, gap, bound = (float(item[k]) for k in ("read", "worst_radius", "margin", "bound"))
    assert round(float(item["read"])) == int(item["rounded"])
    passed = worst < 1 and gap > 0 and bound < .5
    assert int(passed) == int(item["passes"]), (item, result)
    if passed:
        assert round(value) == truth


def profile_radius(u):
    v = np.roll(u, 1)
    d = v-u
    length2 = np.abs(d)**2
    where = (length2 != 0)
    ratio = np.divide(-(u.conj()*d).real, length2, out=np.zeros_like(length2), where=where)
    return abs(u+d*ratio.clip(0, 1)).min()


def check_grid(full):
    archive = dict(prior()) if full else {}
    left = set()
    for n in (32, 137, 576, 1152):
        for count in (4, 5):
            for m in (0, 1, -1):
                left.add(("twist", n, m, count))
            for sign in (-1, 1):
                left.add(("variable", n, sign*3, count))
                if n % 8 == 0:
                    left.add(("alternating", n, sign*n//8, count))
            if n >= 576:
                left.add(("160", n, 0 if n == 576 else -1, count))
    signals = {}
    labels = {}
    for row in rows("grid"):
        name = row["case"]
        n, m, q, i = (int(row[key]) for key in ("n", "winding", "ramps", "id"))
        left.remove((name, n, m, q))
        assert labels.setdefault(i, (name, n, m)) == (name, n, m)
        if name != "160" or full:
            u = archive[n][0] if name == "160" else profile(name, n, m)
            near(row["radius"], profile_radius(u), 1e-7)
            actual = np.arctan2((u*np.roll(u.conj(), 1)).imag, (u*np.roll(u.conj(), 1)).real)
            near(actual.sum()/(2*pi), m)
            raw = measure(u, q)
            compare(row, decode(raw), m)
            signals[i, q] = raw
        else:
            signals[i, q] = None
            compare(row, None, m)
    assert not left and set(labels) == set(range(1, 29))
    remain = {(i, q, eps, s) for i, q in signals for eps in (1e-10, 1e-8, 1e-6, 1e-4, 1e-3)
              for s in (-1, 1)}
    for row in rows("noise"):
        i, q, flip = [int(row[f]) for f in ("id", "ramps", "flip")]
        eps = float(row["error"])
        remain.remove((i, q, eps, flip))
        _, n, m = labels[i]
        values = signals[i, q]
        if values is None:
            compare(row, None, m)
        else:
            sign = np.resize(np.array([1., -1.]), n)
            other = np.resize(np.array([1., -1.]), q)
            compare(row, decode(values+eps*flip*np.outer(other, sign), eps), m)
    assert not remain


def controls():
    expected = {}
    for n in (32, 576, 1152):
        for w in (n//8, -n//8):
            u = profile("alternating", n, w)
            coeff = decode(measure(u, 5))
            assert abs(coeff[5]).max() < 1e-11
            polar = TAU**2*(1j if w > 0 else -1j)
            assert abs(coeff[6]-polar).max() < 1e-11
            expected["harmonics", "alternating", n, w] = 0, polar.imag
    for name, w in (("variable", 3), ("alternating", 4)):
        for m in (w, -w):
            u = profile(name, 32, m)
            gain = decode(3*measure(u, 5), scale=True)
            swap = decode(measure(u, 5, -1))
            near(gain[4], 3)
            near(gain[0], m)
            near(swap[0], -m)
            expected["gain", name, 32, m] = 3, m
            expected["exchange", name, 32, m] = -m, -m
    phase = np.linspace(pi, 2*pi, num=31, endpoint=False)
    u = np.exp(1j*np.r_[0., phase])
    v = u.copy()
    u[1], v[1] = np.exp(1j*(pi+1e-9)), np.exp(1j*(pi-1e-9))
    near(np.angle(np.roll(u, -1)/u).sum(), 0.)
    near(np.angle(np.roll(v, -1)/v).sum(), 2*pi)
    for q in (4, 5):
        dist = abs(measure(u, q)-measure(v, q)).max()
        assert dist <= 4e-9
        expected["cut"+str(q), "pair", 32, 0] = 1, dist
    for row in rows("controls"):
        a, b = expected.pop((row["test"], row["case"], int(row["n"]), int(row["m"])))
        near(row["first"], a, 1e-10)
        near(row["second"], b, 1e-12)
    assert not expected


def report():
    table = rows("grid")
    truth = {r["id"]: int(r["winding"]) for r in table}
    print("clean grid", len(table), "max error", max(abs(float(r["read"])-int(r["winding"])) for r in table))
    tests = rows("noise")
    for num in ("4", "5"):
        for eps in (1e-10, 1e-8, 1e-6, 1e-4, 1e-3):
            batch = [r for r in tests if r["ramps"] == num and float(r["error"]) == eps]
            print(num, eps, "passes", sum(int(r["passes"]) for r in batch), "/", len(batch),
                  "misreads", sum(int(r["rounded"]) != truth[r["id"]] for r in batch))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    continuum()
    check_grid(args.replay)
    controls()
    if args.details:
        report()
    print("177", "full replay" if args.replay else "conditional audit", "passed")
