"""Check the equal-charge comparison and its resolution controls."""
import csv
from collections import defaultdict
from math import hypot, isclose, isfinite
from pathlib import Path
import sys

import numpy as np


def read(name):
    with (Path(__file__).parent/name).open() as file:
        for row in csv.DictReader(file):
            r = {k: float(v) if v != "" else None for k, v in row.items()}
            assert all(x is None or isfinite(x) for x in r.values())
            yield r


def split(rows):
    divided = [r["pieces25"] > 1 and r["pieces50"] > 1 for r in rows]
    return next((rows[j]["time"] for j in range(len(rows)-2) if all(divided[j:j+3])), None)


def check_shapes():
    profiles = {}
    for r in read("shapes.csv"):
        key = r["h"], r["width"], r["m"]
        assert key not in profiles
        profiles[key] = r
        assert r["charge"] == 1000 and r["g"] == 4.5
        assert .5**.5 < r["omega"] < r["e_over_q"] < 1
        assert 0 <= r["residual"] < 1e-7 and r["edge_v"] < .001
        assert r["min_u"] > .2 and r["peak_v"] > .37
    assert len(profiles) == 12
    for m, radius in enumerate((5.25, 9.07, 13.19, 18.67), start=1):
        ref = profiles[.5, 40, m]
        assert abs(ref["r_peak"]-radius) < .006
        assert abs(ref["r_peak"]-profiles[.625, 40, m]["r_peak"]) < .018
        assert abs(ref["r_peak"]-profiles[.5, 48, m]["r_peak"]) < .001
        assert abs(ref["e_over_q"]-profiles[.5, 48, m]["e_over_q"]) < 2e-7
    return profiles


def check_releases(profiles):
    groups = defaultdict(list)
    for r in read("releases.csv"):
        h, m, seed = r["h"], r["m"], r["seed"]
        groups[h, m, seed].append(r)
        assert r["r_peak"] == profiles[h, 40, m]["r_peak"]
        assert abs(r["q_total"]/1000-1) < 1e-9
        assert (r["energy"] is not None) == (r["time"] % 60 == 0)
        assert isclose(hypot(r["nx"], r["ny"], r["nz"]), 1, abs_tol=1e-10)
        assert 0 <= r["gap"] <= 1 and 0 <= r["elongation"] <= 1
        assert r["pieces25"] >= 1 and r["pieces50"] >= 1
        for position in ("inner", "mid", "outer"):
            turn = r["turns_"+position]
            if turn is not None:
                assert turn.is_integer() and r["gap"] >= .05 and r["min_"+position] >= .01
    assert set(groups) == {(h, m, s) for h, s in ((.625, 1), (.625, 2), (.5, 1))
                           for m in range(1, 5)}
    for (h, m, seed), rows in groups.items():
        end = 300 if h == .625 else 180
        assert [r["time"] for r in rows] == list(range(0, end+1, 5))
        first = rows[0]
        assert first["pieces25"] == first["pieces50"] == 1
        assert all(first["turns_"+k] == m for k in ("inner", "mid", "outer"))
        assert max(abs(r["energy"]/first["energy"]-1) for r in rows[::12]) < .002
        if m == 1:
            assert all(r["pieces25"] == r["pieces50"] == 1 for r in rows)
            assert all(r["turns_"+k] == 1 for k in ("inner", "mid", "outer") for r in rows)
        if seed == 1 and m in (3, 4):
            assert split(rows) == {3: 145, 4: 115}[m]
            assert rows[36]["pieces25"] == rows[36]["pieces50"] == m
        if h == .625:
            assert split(rows) == {1: (None, None), 2: (260, 215),
                                   3: (145, 135), 4: (115, 90)}[m][int(seed)-1]
    assert groups[.625, 4, 2][36]["pieces50"] == 5
    assert groups[.625, 4, 2][36]["pieces25"] == 4


def check_probes():
    # The root verification reads the source checkout, outside the staged build.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"08-disturbances"))
    from tracker import probe
    coord = (np.arange(48)-23.5)*.5
    phase = np.angle(coord[:, None]+1j*coord)
    for m in range(-4, 5):
        v = np.stack([np.cos(m*phase), np.sin(m*phase)])
        v = np.broadcast_to(v[..., None], (2, 48, 48, 48))
        assert probe(v, .5, np.zeros(3), np.array([0., 0., 1.]), .6, 5)[1] == m


if __name__ == "__main__":
    check_probes()
    check_releases(check_shapes())
    print("09   Verified equal charge, spatial turn counts and breakup measurements")
