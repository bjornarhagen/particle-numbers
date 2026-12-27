"""Verify moving profile comparisons, momentum tests and overlap with 15."""
import csv
from math import dist, isclose, isfinite, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"16-profiles"))
import profiles


BASE = (.75, 45, .25, 24, .8)
KEY = "h width dt inner gamma seed name time"


def table(path, reference=False):
    data = {}
    with path.open() as file:
        for raw in csv.DictReader(file):
            if reference and (raw.pop("mode") != "coupled" or raw.pop("outer") != "14"):
                continue
            r = {k: v if k == "name" else float(v) for k, v in raw.items()}
            assert all(isfinite(v) for k, v in r.items() if k != "name")
            key = tuple(r[k] for k in KEY.split())
            assert key not in data
            data[key] = r
    return data


def check():
    src = table(HERE.parent/"15-escape"/"history.csv", reference=True)
    data = table(HERE/"motion.csv")
    shape = table(HERE/"profiles.csv")
    assert data.keys() == shape.keys()
    shared = data.keys() & src.keys()
    assert len(shared) == 194
    for k in shared:
        assert all(isclose(src[k][s], data[k][s], abs_tol=1e-10)
                   for s in ("q", "energy", "x", "y", "z", "q12", "peak"))
    cases = [(*BASE, seed, "small") for seed in range(1, 9)]
    cases += [(*BASE, seed, "large") for seed in (1, 5)]
    cases += [(*grid, seed, "small") for seed in (1, 5)
              for grid in ((.75, 45, .125, 24, .8), (.5, 45, .2, 24, .8))]
    cases += [(.375, 45, .125, 24, .8, 1, "small"), (.75, 45, .125, 24, .8, 7, "small"),
              (.75, 57, .25, 33, .8, 7, "small")]
    expected = set()
    for case in cases:
        seed, name = case[-2:]
        end = 2040 if seed in (1, 5) else 1040
        if seed in (6, 7):
            end = 8040 if case[:5] == BASE else 4040
        times = {40, 100, *range(240, end+1, 200), *range(end-200, end+1, 20)}
        if seed in (6, 7):
            times.update(range(840, 1041, 20))
        for time in times:
            k = (*case, time)
            expected.add(k)
            r, s = data[k], shape[k]
            e, q = r["energy"], r["centered"]
            assert e > 0 and 0 < r["q12"] <= r["q"]+1e-8
            assert abs(q/r["q"]-1) < .0002 and isclose(r["e_over_q"], e/q)
            for suffix in ("", "4"):
                square = sum(r["p"+axis+suffix]**2 for axis in "xyz")
                assert isclose(r["m"+suffix+"_over_q"], sqrt(e*e-square)/q)
            assert isclose(s["ratio_m"]*s["rest_over_q"], r["m_over_q"])
            assert 0 < s["coherence"] <= 1 and 0 < s["omega"] < 1
            assert 0 <= s["amplitude_error"] <= min(s["field_error"], s["flat_error"])
            if name == "small" and time >= 1040:
                assert s["field_error"] < .08 and s["flat_error"] > .45
                assert s["coherence"] > .995 and r["q12"]/q > .93
        last, prev = data[*case, end], data[*case, end-200]
        drift = [(last[a]-prev[a])/200 for a in "xyz"]
        velocity = [last["p"+a]/last["energy"] for a in "xyz"]
        assert dist(drift, velocity) < .003
        if seed == 7:
            assert last["m4_over_q"] > 1 and last["m_over_q"] > 1
            assert abs(data[*case, 4040]["q12"]-79.4) < .4
        else:
            assert last["m_over_q"] < 1
    assert data.keys() == expected
    for seed in range(1, 9):
        k = (*BASE, seed, "small", 1040)
        r, s, prev = data[k], shape[k], data[*k[:-1], 840]
        drift = [(r[a]-prev[a])/200 for a in "xyz"]
        assert dist(drift, [r["p"+a]/r["energy"] for a in "xyz"]) < .0021
        assert r["e_over_q"] > 1 and (r["m_over_q"] < 1) == (seed not in (6, 7))
        assert (r["m4_over_q"] < 1) == (seed != 7)
        assert .032 < s["field_error"] < .053 and .53 < s["flat_error"] < .64
        # Repeat the stationary solves at the measured charge.
        axis, u, v, omega = profiles.at_charge(r["centered"])
        inside = np.array([u[1:-1], v[1:-1]])
        rest = profiles.energy(axis[1:-1], inside, omega)[0]
        assert isclose(s["rest_over_q"], rest/r["centered"])
        assert isclose(s["omega"], omega) and isclose(s["predicted_peak"], v[0]**2)
    print(f"18   Verified {len(cases)} moving cores, momentum, drift and compact profile predictions")


if __name__ == "__main__":
    check()
