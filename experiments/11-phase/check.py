"""Check the phase comparisons and the repeated releases from experiment 10."""
from collections import defaultdict
import csv
from math import isclose, isfinite, pi
from pathlib import Path


HERE = Path(__file__).parent


def read(path):
    with path.open() as file:
        for row in csv.DictReader(file):
            kind = row.pop("kind")
            r = {k: float(v) if v else None for k, v in row.items()}
            assert all(v is None or isfinite(v) for v in r.values())
            assert r["g"] == 4.5 or path.parent != HERE
            yield (r["h"], r["width"], r["seed"], kind), r


def check():
    grids = [(.75, 30, seed) for seed in range(1, 9)] + [(.5, 30, 1), (.75, 39, 1)]
    expected = {(*grid, kind) for grid in grids for kind in ("offset", "positive", "negative")}
    starts = {}
    for key, start in read(HERE/"matched.csv"):
        assert key not in starts and 0 < start["max_jump"] < pi/2
        assert start["dt"] == (.2 if key[0] == .5 else .25)
        assert 0 <= start["error"] < 1e-11
        assert abs(start["jz"]-start["jz_over_q"]) < 2e-11
        for field in "x y z yz zx xy radial".split():
            assert (start[field] is None) == (key[-1] == "offset")
        if key[-1] != "offset":
            assert start["radial"] * (1 if key[-1] == "positive" else -1) > 0
        starts[key] = start

    groups = defaultdict(list)
    for key, row in read(HERE/"history.csv"):
        groups[key].append(row)
    assert set(starts) == set(groups) == expected
    for key, rows in groups.items():
        offset = (*key[:3], "offset")
        for field in "e_over_q px py pz jx jy jz".split():
            assert abs(starts[key][field]-starts[offset][field]) < 2e-11
        first = rows[0]
        assert first["faces"] == 0 and first["resolved"] == 13 and first["z_turn"] == 0
        assert first["pieces25"] == first["pieces50"] == 1
        for field in "x y z peak_power center_ratio energy jz_over_q".split():
            assert isclose(first[field], groups[offset][0][field], abs_tol=1e-10)
        assert isclose(first["energy"]/500, starts[key]["e_over_q"])
        assert [r["time"] for r in rows] == list(range(0, 81, 2))
        for r in rows:
            assert abs(r["q_total"]/500-1) < 1e-9 and r["unit"] == 0
            assert (r["energy"] is not None) == (r["time"] % 40 == 0)
            if r["energy"] is not None:
                assert abs(r["energy"]/first["energy"]-1) < .00027
            if 38 <= r["time"] <= 54:
                assert r["pieces25"] == r["pieces50"] == (2 if key == offset else 1)
        split = [r["time"] for r in rows if min(r["pieces25"], r["pieces50"]) > 1]
        if key == offset:
            assert 32 <= split[0] <= 38 and split == list(range(int(split[0]), 81, 2))
            pair = rows[20]
            assert 17 < pair["separation"] < 18.5
            assert .18 < pair["small8"] < .25 and .42 < pair["large8"] < .46
        else:
            assert not split

    # All six shared offset releases must reproduce the full time series.
    earlier = defaultdict(list)
    for key, row in read(HERE.parent/"10-cloud"/"history.csv"):
        if key[-1] == "offset" and row["time"] <= 80:
            earlier[key].append(row)
    assert len(earlier) == 6 and all(groups[k] == v for k, v in earlier.items())
    print("11   Verified ten matched triplets, both region counts and six repeated releases")


if __name__ == "__main__":
    check()
