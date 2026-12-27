"""Validate the saved cloud runs and winding probes without running the solver."""
import csv
from collections import defaultdict
from math import atan2, isclose, isfinite, pi
from pathlib import Path

import winding


def read(name):
    with (Path(__file__).parent/name).open() as file:
        for row in csv.DictReader(file):
            kind = row.pop("kind")
            r = {k: float(v) if v != "" else None for k, v in row.items()}
            assert all(v is None or isfinite(v) for v in r.values())
            yield (r["h"], r["width"], kind, r["g"], r["seed"]), r


def check():
    winding.controls()
    cases = [("round", 4)] + [(k, 4.5) for k in ("round", "stretch", "shear", "flat", "rough", "offset")]
    grids = [(.75, 30, s) for s in range(1, 5)] + [(.5, 30, 1), (.75, 39, 1)]
    expected = {(h, w, k, g, s) for h, w, s in grids for k, g in cases}
    starts = {}
    for key, r in read("starts.csv"):
        assert key not in starts and 0 < r["max_jump"] < pi/2
        assert r["dt"] == (.2 if key[0] == .5 else .25)
        starts[key] = r

    groups = defaultdict(list)
    for key, r in read("history.csv"):
        groups[key].append(r)
        assert abs(r["q_total"]/500-1) < 1e-9
        assert (r["energy"] is not None) == (r["time"] % 40 == 0)
        assert 0 <= r["resolved"] <= 13 and r["unit"] == 0 and r["z_turn"] in (None, 0)
        assert 0 <= r["best_min"] < .10
        if r["best_min"]:
            assert r["best_id"] in range(13) and r["best_turn"] in (-1, 1)
        else:
            assert r["best_id"] is None and r["best_turn"] is None
        assert 0 <= r["local_count"] <= r["faces"]
        assert (r["local_count"] > 0) == (r["local_best"] >= .08)
        for axis in "xyz":
            p = r["p"+axis]
            assert (p is not None) == (r["local_best"] > 0)
            if p is not None:
                assert abs(p-r[axis]) <= 6+1e-9

    assert set(starts) == set(groups) == expected and len(groups) == 42
    for key, rows in groups.items():
        h, width, kind, g, seed = key
        assert [r["time"] for r in rows] == list(range(0, 241, 2))
        initial = rows[0]
        assert initial["faces"] == 0 and initial["resolved"] == 13 and initial["z_turn"] == 0
        assert isclose(initial["energy"]/500, starts[key]["e_over_q"])
        assert isclose(initial["jz_over_q"], starts[key]["jz_over_q"], abs_tol=1e-10)
        assert max(abs(r["energy"]/initial["energy"]-1) for r in rows[::20]) < .005
        if kind == "round":
            late = rows[100:]  # time 200 through 240
            if g == 4:
                assert max(r["moving12"] for r in late) < .11
            else:
                assert min(r["moving12"] for r in late) > .60
                assert min(r["coherence"] for r in late) > .99
                if (h, width) == (.75, 30):
                    z = [complex(r["mean_re"], r["mean_im"]) for r in rows]
                    steps = [b*a.conjugate() for a, b in zip(z, z[1:])]
                    angles = [atan2(s.imag, s.real) for s in steps]
                    assert min(map(abs, z)) > .29 and max(map(abs, angles)) < 2.01
                    assert 33.7 < sum(angles)/(2*pi) < 34
        if kind == "rough" and seed == 1:
            assert [r["time"] for r in rows if r["local_count"]] == [4, 6, 8, 10, 12]
        if kind == "offset":
            pair = rows[20]  # time 40
            assert pair["pieces50"] == pair["pieces25"] == 2
            assert 17 < pair["separation"] < 19
            assert .19 < pair["small8"] < .22 and .43 < pair["large8"] < .46
    print("10   Verified 42 cloud releases, charge, winding, concentration and paired regions")


if __name__ == "__main__":
    check()
