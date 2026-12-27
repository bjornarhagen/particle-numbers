"""Verify branch equations, phase probes and finite radius measurements."""
import argparse
import csv
from math import atan2, ceil, cos, isclose, pi, sin, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COEF = .16/1.00075


def rows(name, earlier=False):
    path = HERE/(name+".csv")
    if earlier and not path.exists():
        path = HERE.parent/"160-binary"/path.name.replace("160.", ".")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def near(x, y, tol=1e-8):
    assert isclose(float(x), y, rel_tol=0, abs_tol=tol), (x, y, tol)


def verify_branches():
    items = rows("branches")
    remaining = {(l, w, j) for l in (216, 8*pi) for w in range(-3, 4)
                 for j in (-8, -4, -2, -1, 0, 1, 2, 4, 8) if l == 216 or abs(w) != 2}
    for row in items:
        length, w, j = float(row["length"]), int(row["m"]), int(row["j"])
        remaining.remove((length, w, j))
        d = 160 if length == 216 else .5
        near(row["gamma"], d)
        x = 2*pi/length
        a, b = (w*x)**2, (j*x)**2
        r = 1-a
        lo, hi = [b+r+s*sqrt(r*r+4*a*b) for s in (-1, 1)]
        near(row["low"], lo)
        near(row["high"], hi)
        near(row["abs_m"], abs(w))
        near(row["speed2"], (1-3*a)/(1-a))
        near((lo+hi)/2, b+r)
        near(lo*hi, b*(2-6*a+b))
        for stem, level in zip(("lo", "hi"), (lo, hi), strict=True):
            roots = (complex(float(row[stem+i+"r"]), float(row[stem+i+"i"])) for i in "12")
            u, v = roots
            assert abs(u+v+d) < 1e-9 and abs(u*v-level) < 1e-9
            assert abs((u*u+d*u+level)) < 1e-9
        if j > 0:
            near(row["signed"], w)
        else:
            assert row["signed"] == ""
        if length == 8*pi and j == 1:
            if not w:
                near(lo, d*d/4)
            elif abs(w) == 1:
                assert 0 < lo < d*d/4
            else:
                assert lo < 0
    assert not remaining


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


def estimate(a, delta, n):
    # Common rescaling of both coordinates by (1−cos δ)/2.
    x = a[1]-(a[0]+a[2])/2
    y = .5*(a[0]-a[2])*sin(delta)/(1+cos(delta))
    return atan2(y, x)*n/(2*pi)


def observations(full):
    archive = dict(prior()) if full else {}
    expected = {("twist", n, m, r, 0, j) for n in (32, 137, 576, 1152)
                for j in (1, n//4) for r in (.5, 1) for a in (0, 1, 3, n//4, (n-1)//2)
                for m in {a, -a}}
    expected.update(("160", n, None, None, i, j) for n in (576, 1152)
                    for i in range(0, n, n//4) for j in (1, n//4))
    seen = {}
    for i, row in enumerate(rows("observations"), 1):
        assert i == int(row["id"])
        case = row["case"]
        n, w, site, j = (int(row[k]) for k in ("n", "winding", "site", "j"))
        delta = pi/4*sin(2*pi*j/n)
        measures = tuple(float(row[key]) for key in ("minus", "base", "plus"))
        if case == "twist":
            rho = round(float(row["center"])*2)/2
            expected.remove((case, n, w, rho, site, j))
            near(row["center"], rho)
            near(row["radius"], rho*cos(pi*w/n))
            near(row["left"], w)
            near(row["right"], w)
            step = 2*pi*w/n
            for obs, b in zip(measures, (-1, 0, 1), strict=True):
                near(obs, rho*(1+(1-rho**2)/1601.2+2*COEF*(cos(step+b*delta)-1)), 1e-12)
            near(row["c"], 4*rho*COEF*cos(step), 1e-7)
            near(row["d"], 4*rho*COEF*sin(step), 1e-7)
        else:
            expected.remove((case, n, None, None, site, j))
            if full:
                u, known, minimum = archive[n]
                near(w, known)
                near(row["center"], abs(u[site]), 1e-7)
                near(row["radius"], minimum, 1e-7)
                near(row["left"], np.angle(u[site]/u[site-1])*n/(2*pi), 1e-5)
                near(row["right"], np.angle(u[site+1]/u[site])*n/(2*pi), 1e-5)
                center = (1+(1-abs(u[site])**2)/1601.2-2*COEF)*u[site]
                local = []
                for b in (-1, 0, 1):
                    phase = np.exp(1j*delta*b)
                    local.append(abs(center+COEF*(phase*u[site+1]+phase.conjugate()*u[site-1])))
                for x, y in zip(measures, local, strict=True):
                    near(x, y, 1e-7)
        a, b, c = measures
        near(row["c"], (b-(a+c)/2)/sin(delta/2)**2, 1e-7)
        near(row["d"], (a-c)/sin(delta), 1e-7)
        x = estimate(measures, delta, n)
        near(row["read"], x, 2e-6)
        assert round(x) == int(row["rounded"])
        seen[i] = n, j, w, float(row["center"]), measures, case
    assert not expected and len(seen) == 160
    return seen


def noise(seen):
    remaining = {(i, err) for i, data in seen.items() if data[-1] == "twist"
                 for err in (1e-10, 1e-8, 1e-5, 1e-3)}
    for row in rows("robustness"):
        i, eps = int(row["id"]), float(row["error"])
        remaining.remove((i, eps))
        n, j, w, rho, values, _ = seen[i]
        angle = pi/4*sin(2*pi*j/n)
        threshold = 4*COEF*rho*sin(pi/n)
        bound = eps*sqrt(4/sin(angle/2)**4+4/sin(angle)**2)
        near(row["threshold"], threshold)
        near(row["bound"], bound, 1e-6)
        count = 0
        for mask in range(8):
            a = [v+(eps if mask & (1 << pos) else -eps) for pos, v in enumerate(values)]
            count += round(estimate(a, angle, n)) != w
        assert count == int(row["failed_corners"]), (row, count)
        assert int(row["protected"]) == int(bound < threshold)
        assert bound >= threshold or not count
    assert not remaining


def controls():
    expected = {
        ("Altman", 0): ((5*sqrt(19)+4)/27, (5*sqrt(19)-4)/27),
        ("passive", 3): (0, 0), ("alias", 35): (3, 3), ("one_site", 0): (1, 0)}
    for m in (-3, 3):
        expected["exchange", m] = m, -m
        expected["drop", m] = m, 0
    for item in rows("controls"):
        a, b = expected.pop((item["test"], int(item["m"])))
        near(item["first"], a)
        near(item["second"], b)
    assert not expected


def details(seen):
    for kind in ("twist", "160"):
        tab = [r for r in rows("observations") if r["case"] == kind]
        misses = [r for r in tab if int(r["rounded"]) != int(r["winding"])]
        print(kind, "misses", len(misses), "of", len(tab), "maximum error",
              max(abs(float(r["read"])-int(r["winding"])) for r in tab))
    for error in (1e-10, 1e-8, 1e-5, 1e-3):
        for high in (False, True):
            tab = [r for r in rows("robustness") if float(r["error"]) == error
                   and (seen[int(r["id"])][1] != 1) == high]
            print("error", error, "high" if high else "low", "protected rows",
                  sum(int(r["protected"]) for r in tab), "of", len(tab),
                  "failed corners", sum(int(r["failed_corners"]) for r in tab),
                  "at 1152", sum(int(r["failed_corners"]) for r in tab
                                 if seen[int(r["id"])][0] == 1152))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    verify_branches()
    table = observations(args.replay)
    noise(table)
    controls()
    if args.details:
        details(table)
    print("175", "full replay" if args.replay else "conditional audit", "passed")
