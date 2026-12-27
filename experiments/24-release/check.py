"""Check grid-matched thresholds, both readings and loss of inversion symmetry."""
from collections import defaultdict
import csv
from math import isclose, isfinite, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
KEY = "h width dt delta multiple uneven"
GRIDS = ((1., 40, .4), (1., 40, .2), (1., 56, .4), (.75, 40.5, .3))


def read(path, fields):
    with path.open() as file:
        for row in csv.DictReader(file):
            r = {k: float(x) for k, x in row.items() if x and k != "branch"}
            assert all(isfinite(v) for v in r.values())
            yield tuple(r[k] for k in fields.split()), r


def check():
    ref = dict(read(HERE.parent/"23-cube"/"profiles.csv", "h width dt delta"))
    trials, tracks = {}, defaultdict(list)
    for k, r in read(HERE/"trials.csv", KEY):
        assert k not in trials
        trials[k] = r
    for k, row in read(HERE/"tracks.csv", KEY):
        tracks[k].append(row)
    settings = [(s*a, u) for a in (.95, .99, 1.01, 1.05) for s in (-1, 1) for u in (0, 1)]
    settings.append((0, 0))
    expected = {(*g, d, a, u) for g in GRIDS for d in (.25, .0625, .015625)
                for a, u in settings}
    assert trials.keys() == tracks.keys() == expected
    for k, r in trials.items():
        d, a, uneven = k[3:]
        fold = ref[*k[:3], 0]
        series = tracks[k]
        assert series[0]["time"] == 0 and series[-1]["time"] == r["last"]
        assert all(x["time"] < y["time"] for x, y in zip(series, series[1:]))
        assert abs(r["q_start"]-fold["q"]-d) < 1e-9 and r["max_error"] < 1e-9
        assert isclose(r["critical"], fold["critical"]*d**.75)
        assert isclose(r["scale"], fold["scale"]*sqrt(d))
        assert isclose(r["rate"], fold["rate"]*d**.25)
        assert r["drift"] < .005
        if uneven:
            assert .00025 < r["max_odd"] < .0025
        else:
            assert r["max_odd"] < 1e-10
        for t in series:
            assert isclose(t["tau"], t["time"]*r["rate"])
            assert abs(t["q"]-r["q_start"]) < 1e-9
            assert abs((fold["v0"]-t["center"])/r["scale"]-t["y"]) < 1e-8
            assert abs((r["q12_fold"]-t["q12"])/r["scale12"]-t["z"]) < 1e-8
        if not a:
            assert r["center_exit"] == r["charge_exit"] == 0
            assert max(abs(t["center"]-series[0]["center"]) for t in series) < 1e-10
            continue
        opposite = trials[*k[:4], -a, uneven]
        assert isclose(r["energy"], opposite["energy"], rel_tol=1e-11)
        if uneven:
            still = trials[*k[:4], 0, 0]["energy"]
            original = trials[*k[:4], a, 0]["energy"]
            assert abs((r["energy"]-still)/(original-still)-2) < .001
        for field, col in (("y", "center_exit"), ("z", "charge_exit")):
            entered = next(t["time"] for t in series if t[field] >= -.35)
            finish = next(t for t in series if t["time"] >= entered and not -.75 <= t[field] <= 2)
            assert r[col] == (1 if finish[field] > 2 else -1)
            if field == "y":
                assert (entered, finish["time"]) == (r["entry"], r["exit"])
        expands = abs(a) > 1
        if uneven:
            expands = d == .25 or abs(a) >= .99
        elif d == .25 and a == -.99:
            expands = True
        assert r["center_exit"] == r["charge_exit"] == (1 if expands else -1)
    print("24   Verified 204 full cube releases, paired energies and both excursion tests")


if __name__ == "__main__":
    check()
