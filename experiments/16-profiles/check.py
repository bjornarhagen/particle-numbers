"""Check the spherical profiles and test the radial solver independently."""
import csv
from math import isclose, isfinite

import numpy as np

import profiles as p


def controls():
    r = p.interior(.25, 96)
    w = .988
    f = p.solve(r, w)
    d = np.random.default_rng(16).normal(size=f.shape)*np.exp(-r*r/32)
    eps = 1e-6
    # Recover an arbitrary displacement from the corresponding force change.
    rhs = (p.force(r, f-eps*d, w)-p.force(r, f+eps*d, w))/(2*eps)
    np.testing.assert_allclose(p.linear(r, f, w, rhs), d, atol=1e-8, rtol=0)

    # Use a nonstationary test field so the slope of E - w Q is nonzero.
    g = np.array([1-.2*np.exp(-r*r/16), .4*np.exp(-r*r/4)])
    expected = -4*np.pi*r[0]*np.sum(r*r*d*p.force(r, g, w))
    minus, plus = (p.energy(r, a, w)[0]-w*p.charge(r, a, w) for a in (g-eps*d, g+eps*d))
    assert isclose((plus-minus)/(2*eps), expected, rel_tol=1e-7)

    # Use fresh solutions on each side of w to check the implicit slope and dE/dQ.
    for w in (.90, .975, .988, .994, .998):
        grid, u, v, _ = p.at_frequency(w)
        r, f = grid[1:-1], np.array([u[1:-1], v[1:-1]])
        dw = 1e-5
        values = []
        for offset in (-2, -1, 1, 2):
            x = w + offset*dw
            g = p.solve(r, x, f)
            values.append((p.charge(r, g, x), p.energy(r, g, x)[0]))
        dq, de = np.dot([1, -8, 8, -1], values)/(12*dw)
        assert isclose(dq, p.slope(r, f, w), rel_tol=1e-6)
        assert abs(de/dq-w) < 1e-8


def check():
    controls()
    table = {}
    with (p.HERE/"profiles.csv").open() as file:
        reader = csv.DictReader(file)
        assert reader.fieldnames == p.FIELDS.split()
        for record in reader:
            row = {k: float(v) for k, v in record.items() if k != "kind"}
            assert all(map(isfinite, row.values()))
            grid = row["h"], row["width"]
            kind = record["kind"]
            q, w, e = row["q"], row["omega"], row["energy"]
            tag = w if kind == "scan" else round(q) if kind in ("compact", "diffuse") else None
            key = grid, kind, tag
            assert key not in table
            table[key] = row
            assert .86 < w < 1 and isclose(e/q, row["e_over_q"])
            assert 0 < row["u0"] < 1 and 0 < row["v0"] < .51
            assert 5 < row["rms"] < 28 and .20 < row["inside12"] < 1
            assert 0 < row["edge_v"] < 1e-6 and 0 <= row["residual"] < 3e-12
            assert abs((e-w*q-2*row["gradient"]/3)/q-row["virial"]) < 1e-11
            assert abs(row["virial"]) < 1e-5

    freq = sorted((*p.LOW, p.START, *p.HIGH))
    all_keys = {(grid, "scan", w) for grid in p.GRIDS for w in freq}
    all_keys |= {(grid, k, None) for grid in p.GRIDS for k in ("fold", "binding")}
    wide = (.0625, 256)
    all_keys |= {(wide, k, q) for k in ("compact", "diffuse") for q in (70, 80, 100, 110)}
    assert table.keys() == all_keys
    for grid in p.GRIDS:
        fold, binding = (table[grid, k, None] for k in ("fold", "binding"))
        assert 66.8 < fold["q"] < 66.9 and abs(fold["dq_dw"]) < 1e-6
        assert 77.5 < binding["q"] < 77.7 and abs(binding["e_over_q"]-1) < 1e-10
        rows = [table[grid, "scan", w] for w in freq]
        assert all(a["u0"] < b["u0"] and a["v0"] > b["v0"] for a, b in zip(rows, rows[1:]))
        for row in rows:
            assert row["q"] > fold["q"]
            assert (row["dq_dw"] < 0) == (row["omega"] < fold["omega"])
            assert (row["e_over_q"] < 1) == (row["omega"] < binding["omega"])

    for k in ("fold", "binding"):
        coarse, medium, fine, wider = (table[g, k, None]["q"] for g in p.GRIDS)
        assert 3.9 < (medium-coarse)/(fine-medium) < 4.1
        assert abs(fine-medium) < .004 and abs(wider-medium) < 1e-7

    for q in (70, 80, 100, 110):
        a, b = (table[wide, k, q] for k in ("compact", "diffuse"))
        assert isclose(a["q"], q) and isclose(b["q"], q)
        assert a["dq_dw"] < 0 < b["dq_dw"] and a["omega"] < b["omega"]
        assert a["energy"] < b["energy"] and (a["energy"] < q) == (q > 70)
        assert b["energy"] > q and a["inside12"] > b["inside12"] and a["rms"] < b["rms"]
    # Recreate one pair from the charge alone and recompute the integral.
    for k in ("compact", "diffuse"):
        r, u, v, w = p.at_charge(80, k, *wide)
        assert (r[0], r[-1], u[-1], v[-1]) == (0, wide[1], 1, 0)
        assert isclose(w, table[wide, k, 80]["omega"])
        assert isclose(4*np.pi*w*wide[0]*np.sum((r*v)**2), 80)
    print("16   Verified spherical profiles, two charge branches, energy crossing and slopes")


if __name__ == "__main__":
    check()
