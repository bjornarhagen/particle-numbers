"""Validate the saved comparisons independently of the simulation code."""
import csv
from collections import defaultdict
from math import hypot, isclose, isfinite
from pathlib import Path


def read(name):
    with (Path(__file__).parent/name).open() as file:
        for row in csv.DictReader(file):
            values = {k: float(v) if v != "" else None for k, v in row.items()}
            assert all(x is None or isfinite(x) for x in values.values())
            yield values


def loops():
    pairs = defaultdict(dict)
    for r in read("loops.csv"):
        pair = pairs[r["h"], r["radius"], r["rate"]]
        assert r["g"] not in pair
        pair[r["g"]] = r
        assert r["dt"] == .4*r["h"]
        assert 5 < r["first_empty"] < r["next_present"] <= 18
        assert (r["near5"] is None) == (r["rate"] == 0)
    assert set(pairs) == {(h, r, w) for h in (.125, .25) for r in (6, 10) for w in (0, .6, .8)}
    for (_, _, rate), pair in pairs.items():
        a, b = pair[4], pair[4.5]
        assert len(pair) == 2 and a["charge"] == b["charge"]
        assert b["first_empty"] < a["first_empty"]
        if rate:
            assert 0 < b["near5"] < a["near5"] < 1
    assert pairs[.125, 6, .8][4.5]["first_empty"] == 5.35


def profiles():
    table = {}
    for r in read("profiles.csv"):
        h, width, g, q, vortex = (r[k] for k in ("h", "width", "g", "charge", "initial_rings"))
        key = h, width, g, q, vortex
        assert key not in table
        table[key] = r
        assert r["rings"] == 0 and r["min_u"] > .4 and 0 <= r["residual"] < 1e-7
        if g == 4.5:
            assert .5**.5 < r["omega"] < r["e_over_q"] < 1
            assert .93 < r["inside12"] < .96 and r["edge_v"] < .003
        else:
            assert g == 4 and r["e_over_q"] > 1 and r["inside12"] < .03
    assert len(table) == 14
    for q in (300, 500):
        ref = table[.25, 32, 4.5, q, 0]
        for h, width in ((.5, 24), (.375, 24), (.5, 32), (.25, 32)):
            a = table[h, width, 4.5, q, 0]
            assert abs(a["e_over_q"]-ref["e_over_q"]) < .00013
            if width == 32:
                b = table[h, width, 4.5, q, 1]
                for field in ("e_over_q", "inside12", "omega", "peak_v", "min_u"):
                    assert abs(a[field]-b[field]) < 1e-7
    assert table[.5, 32, 4, 500, 0]["inside12"] < table[.5, 24, 4, 500, 0]["inside12"]


def releases():
    groups = defaultdict(list)
    for r in read("release.csv"):
        key = tuple(r[k] for k in ("h", "width", "epsilon", "dt_over_h", "charge"))
        groups[key].append(r)
        assert abs(r["q_total"]/r["charge"]-1) < 1e-9
        assert isclose(hypot(r["cos2"], r["sin2"]), r["asymmetry"], abs_tol=1e-11)
        assert (r["energy"] is not None) == (r["time"] % 60 == 0)
        assert r["pieces25"] >= 1 and r["pieces50"] >= 1
    tests = [(.5, 24, e, .4) for e in (0, .025, .05)]
    tests += [(.5, 24, .05, .2), (.375, 24, .05, .4), (.5, 32, .05, .4)]
    assert set(groups) == {(*test, q) for test in tests for q in (300, 500)}
    for (_, _, eps, _, q), rows in groups.items():
        assert [r["time"] for r in rows] == list(range(0, 241, 3))
        e0 = rows[0]["energy"]
        assert e0 < q and max(abs(r["energy"]/e0-1) for r in rows[::20]) < .001
        assert .94*eps <= rows[0]["asymmetry"] <= eps+1e-12
        assert rows[0]["turns"] == 1
        if q == 500 or not eps:
            assert max(r["asymmetry"] for r in rows) < .06
            assert all(r["turns"] == r["pieces25"] == r["pieces50"] == 1 for r in rows)
            assert min(r["inside12"] for r in rows) > .93
            if q == 500:
                assert min(r["min_circle_v"] for r in rows) > .43
                assert min(r["inside12"] for r in rows) > .95
        else:
            delay = 24 if eps == .025 else 0
            for column, first in (("pieces50", 99), ("pieces25", 114)):
                assert next(r["time"] for r in rows if r[column] > 1) == first + delay
            if eps == .05:
                assert rows[40]["turns"] == 1 and rows[40]["pieces25"] == rows[40]["pieces50"] == 2
            late = rows[60]  # t=180
            assert late["pieces25"] == late["pieces50"] == 2
            assert late["asymmetry"] > .75 and rows[-1]["inside12"] < .1


if __name__ == "__main__":
    loops()
    profiles()
    releases()
    print("07   Verified free loops, fixed-charge profiles and 3D disturbances")
