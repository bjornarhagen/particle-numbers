"""Reconstruct the launch comparisons and both excursions from the stored series."""
from collections import defaultdict
import csv
from math import isclose, isfinite, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
KEY = "h width dt delta size sign shape"
GRIDS = ((1, 40, .4), (1, 40, .2), (1, 56, .4), (.75, 40.5, .3))
PATTERNS = "standard quadratic optimal cancel uneven mixed".split()


def read(path, fields):
    with path.open() as file:
        for row in csv.DictReader(file):
            r = {k: (x if k in ("shape", "branch") else float(x)) for k, x in row.items() if x}
            assert all(isfinite(x) for x in r.values() if not isinstance(x, str))
            yield tuple(r[k] for k in fields.split()), r


def check():
    phases = defaultdict(list)
    for key, row in read(HERE/"phases.csv", "h width dt shape"):
        phases[key].append(row)
    assert phases.keys() == {(*g, name) for g in GRIDS for name in PATTERNS[:4]}
    for (h, w, dt, name), rows in phases.items():
        assert [t["radius"] for t in rows] == [j*h for j in range(round(w/h))]
        assert rows[0]["phase"] == 0 and all(t["power"] > 0 for t in rows)
        assert all(t["overlap"] == rows[0]["overlap"] for t in rows)
        for t in rows:
            x = t["radius"]**2
            if name == "standard":
                assert isclose(t["phase"], x/(100+x))
            if name == "quadratic":
                assert isclose(t["phase"], rows[1]["phase"]*x/h**2)
    trials, tracks = {}, defaultdict(list)
    for key, row in read(HERE/"trials.csv", KEY):
        assert key not in trials
        trials[key] = row
    for key, row in read(HERE/"tracks.csv", KEY):
        tracks[key].append(row)
    conditions = {(*g, .015625) for g in GRIDS} | {(*GRIDS[0], d) for d in (.0625, .00390625)}
    expected = {(*s, a, sign, name) for s in conditions for name in PATTERNS for sign in (-1, 1)
                for a in ((.68, .74, .85, 1.05) if name in PATTERNS[1:3] else (.85, 1.05))}
    assert trials.keys() == tracks.keys() == expected
    folds = dict(read(HERE.parent/"23-cube"/"profiles.csv", "h width dt delta"))
    for k, r in trials.items():
        grid, base = k[:3], k[:4]
        d, size, sign, name = k[3:]
        fold = folds[*grid, 0]
        ref = trials[*base, .85, 1, "standard"]
        assert abs(r["q_start"]-fold["q"]-d) < 1e-9 and r["max_error"] < 1e-9
        assert abs((r["energy"]-r["extra"])-(ref["energy"]-ref["extra"])) < 1e-10
        match = trials[*base, size, 1, "quadratic"]
        assert isclose(r["extra"], match["extra"], rel_tol=1e-9)
        assert isclose(r["critical"], fold["critical"]*d**.75)
        assert isclose(r["scale"], fold["scale"]*sqrt(d))
        efficiency = r["overlap"]**2
        if name in PATTERNS[:4]:
            assert r["overlap"] == phases[*grid, name][0]["overlap"]
        if name == "standard":
            assert .49 < efficiency < .51
        elif name == "quadratic":
            assert .986 < efficiency < .989
        elif name == "optimal":
            assert isclose(efficiency, 1)
        elif name == "mixed":
            assert isclose(2*efficiency, ref["overlap"]**2)
        else:
            assert efficiency < 1e-20
        assert isclose(r["predicted"], r["amplitude"]/r["critical"]*r["overlap"]/ref["overlap"])
        seq = tracks[k]
        assert seq[0]["time"] == 0 and seq[-1]["time"] == r["last"]
        assert all(a["time"] < b["time"] for a, b in zip(seq, seq[1:]))
        for t in seq:
            assert abs(t["q"]-r["q_start"]) < 1e-9
            assert abs((fold["v0"]-t["center"])/r["scale"]-t["y"]) < 1e-8
            assert abs((r["q12_fold"]-t["q12"])/r["scale12"]-t["z"]) < 1e-8
        for field, col in (("y", "center_exit"), ("z", "charge_exit")):
            first = next((t["time"] for t in seq if t[field] >= -.35), None)
            if name in ("cancel", "uneven"):
                assert first is None and r[col] == 0 and seq[-1]["tau"] >= 18
                continue
            end = next(t for t in seq if t["time"] >= first and not -.75 <= t[field] <= 2)
            assert r[col] == (1 if end[field] > 2 else -1) == (1 if r["predicted"] > 1 else -1)
            if field == "y":
                assert (first, end["time"]) == (r["entry"], r["exit"])
    print("28   Verified equal energy, phase efficiencies and 192 paired excursion tests")


if __name__ == "__main__":
    check()
