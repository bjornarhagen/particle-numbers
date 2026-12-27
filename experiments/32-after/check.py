"""Verify equal finite launch costs, recorded crossings and late charge bounds."""
from collections import defaultdict
import csv
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = (.25, 320, .1)
SETTINGS = {(*g, d) for g in (BASE, (.25, 448, .1), (.125, 320, .05))
            for d in (.0625, .015625)} | {(*BASE, .25), (*BASE, .00390625)}
PATTERNS = ("standard", "quadratic", "optimal", "cancel")


def read(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            r = {k: float(v) for k, v in row.items() if v and k != "shape"}
            assert all(isfinite(v) for v in r.values())
            yield (*(r[k] for k in "h width dt delta size sign".split()), row["shape"]), r


def check():
    trials, traces = {}, defaultdict(list)
    for key, r in read("trials.csv"):
        assert key not in trials
        trials[key] = r
    for key, t in read("history.csv"):
        traces[key].append(t)
    expected = {(*g, 0, 0, "standard") for g in SETTINGS}
    expected.update((*g, a, s, p) for g in SETTINGS for a in (.85, 1.05)
                    for s in (-1, 1) for p in PATTERNS)
    assert trials.keys() == traces.keys() == expected
    for key, r in trials.items():
        base = key[:4]
        delta, size, sign, name = key[3:]
        ref = trials[*base, 0, 0, "standard"]
        assert abs(r["q_start"]-(ref["q_fold"]+delta)) < 1e-9
        assert r["max_error"] < 2e-10
        assert abs(r["energy"]-ref["energy"]-r["extra"]) < 1e-10
        if size:
            assert r["kick"] == -trials[*base, size, -sign, name]["kick"]
            assert isclose(r["extra"], trials[*base, size, 1, "standard"]["extra"])
            if name == "standard":
                assert isclose(r["kick"], sign*size*r["critical"])
        else:
            assert r["kick"] == r["extra"] == 0
        seq = traces[key]
        grid = list(range(0, 4001, 50))+list(range(4500, 80001, 500))
        events = {r[k] for k in ("exit_time", "half_time", "spread_time") if k in r}
        assert [t["time"] for t in seq] == sorted(set(grid) | events)
        assert isclose(r["last_sink"], seq[-1]["sink"])
        center = seq[0]["center"]+r["scale"]*seq[0]["y"]
        for t in seq:
            assert abs(t["center"]+r["scale"]*t["y"]-center) < 1e-10
            assert abs(t["q"]+t["sink"]-r["q_start"]) < 1e-9
            if t["time"] >= 60000:
                for suffix in ("12", "30"):
                    assert r["late_min"+suffix] <= t["q"+suffix] <= r["late_max"+suffix]
        for field, condition in (("half_time", lambda t: t["center"] < center/2),
                                 ("spread_time", lambda t: t["q30"] < .1*r["q_start"])):
            when = next((t["time"] for t in seq if condition(t)), None)
            assert when == r.get(field)
        if not sign or name == "cancel":
            assert r["exit"] == 0 and not events
        else:
            expands = name != "standard" or size > 1
            assert r["exit"] == (1 if expands else -1)
            point = next(t for t in seq if t["time"] == r["exit_time"])
            assert point["y"] > 2 if expands else point["y"] < -.75
        if r["exit"] == 1:
            assert r["exit_time"] < r["half_time"] < r["spread_time"]
            assert r["late_max30"] < .0014*r["q_start"]
        else:
            assert "spread_time" not in r and "half_time" not in r
            assert r["late_min30"] > .998*r["q_start"]
    print("32   Verified 136 long spherical runs, first departures and late charge ranges")


if __name__ == "__main__":
    check()
