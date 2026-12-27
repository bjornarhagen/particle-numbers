"""Check cubic stationary states and the projection independently of charge fitting."""
import csv
from math import isclose, isfinite, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"16-profiles"))
import cube


def differences(ref):
    """Resample nearby charges, central values and weighted phase averages."""
    grid = tuple(ref[x] for x in ("h", "width", "dt"))
    c = cube.Cube(grid)
    w = ref["w"]
    f = c.solve(w)
    assert abs(c.charge(f, w)-ref["q"]) < 1e-8
    assert abs(f[1, 0, 0, 0]-ref["v0"]) < 1e-10
    eps = 3e-6
    q, center, mean = [], [], []
    for t in (w-eps, w, w+eps):
        a = c.solve(t, f)
        power = a[1]**2*c.weights
        q.append(c.charge(a, t))
        center.append(a[1, 0, 0, 0])
        mean.append(np.sum(power*c.r2/(100+c.r2))/np.sum(power))
    assert q[0] > q[1] < q[2]
    curvature = (q[2]+q[0]-2*q[1])/eps**2
    assert isclose(curvature, ref["curvature"], rel_tol=2e-5)
    scale = (center[0]-center[2])/(2*eps)*sqrt(2/curvature)
    projection = -q[1]*(mean[2]-mean[0])/(2*eps*ref["inertia"])
    assert isclose(scale, ref["scale"], rel_tol=2e-5)
    assert isclose(projection, ref["projection"], rel_tol=2e-6)


def check():
    cube.controls()
    records = {}
    with (HERE/"profiles.csv").open() as file:
        for raw in csv.DictReader(file):
            branch = raw.pop("branch")
            r = {k: float(x) for k, x in raw.items() if x}
            assert all(isfinite(v) for v in r.values())
            grid = (r["h"], r["width"], r["dt"])
            key = (*grid, branch, r["delta"])
            assert key not in records
            records[key] = r
    grids = cube.GRIDS+((1., 40, .05), (.75, 40.5, .05), (.5, 40, .05), (.5, 56, .05))
    expected = {(*g, "fold", 0) for g in grids}
    expected.update((*g, b, d) for g in cube.GRIDS for b in ("compact", "diffuse")
                    for d in cube.DELTAS)
    assert records.keys() == expected
    for k, r in records.items():
        assert r["residual"] < 1e-12 and 0 < r["u0"] < 1 and r["v0"] > 0
        grid, branch, delta = k[:3], k[3], k[4]
        base = records[*grid, "fold", 0]
        assert abs(r["q"]-base["q"]-delta) < 1e-8
        if branch == "fold":
            assert abs(r["slope"]) < 1e-7 and r["curvature"] > 0
            assert 64 < r["q"] < 67 and .298 < r["critical"] < .308
            rate = (2*r["curvature"]/(1-(r["w"]*r["dt"]/2)**2)/r["inertia"]**2)**.25
            assert isclose(rate, r["rate"])
            critical = sqrt(8/(3*r["curvature"]))*rate/abs(r["projection"])
            assert isclose(critical, r["critical"])
        else:
            assert (r["w"] < base["w"]) == (r["v0"] > base["v0"]) == (branch == "compact")
    coarse, medium, fine = [records[*g, "fold", 0] for g in grids[4:7]]
    assert coarse["q"] < medium["q"] < fine["q"]
    assert abs(coarse["anisotropy"]) > abs(medium["anisotropy"]) > abs(fine["anisotropy"])
    differences(records[*cube.BASE, "fold", 0])
    print("23   Verified eight 3D minima, both branches, curvature and impulse coefficient")


if __name__ == "__main__":
    check()
