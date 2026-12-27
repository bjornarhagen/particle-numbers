"""Test the projected current, first expansion and the travel time on recoil."""
from collections import defaultdict
import csv
from math import acosh, cosh, isclose, isfinite, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"16-profiles"))
import profiles as p


GRIDS = ((.25, 192, .1, 0.), (.25, 192, .05, 0.), (.125, 192, .05, 0.), (.25, 320, .1, .6))
DELTAS = tuple(16.**-i for i in range(2, 6))
MAGNITUDES = (.8, .95, .99, 1., 1.01, 1.05, 1.2)


def read(path):
    with path.open() as file:
        for row in csv.DictReader(file):
            r = {k: float(v) for k, v in row.items()}
            assert all(isfinite(v) for v in r.values())
            grid = tuple(r[k] for k in ("h", "width", "dt", "damping"))
            d = min(DELTAS+(1., 1/16), key=lambda x: abs(x-r["delta"]))
            assert isclose(d, r["delta"], rel_tol=1e-12)
            yield (*grid, d), r


def coefficient(ref):
    """Independent derivative of the power-weighted mean of the phase shape."""
    w = ref["w"]
    r = p.interior(ref["h"], ref["width"])
    f = p.solve(r, w, p.solve(r, p.START))

    def mean(t):
        weight = (r*p.solve(r, t, f)[1])**2
        return (weight@(r*r/(100+r*r)))/weight.sum()

    eps = 1e-6
    return -ref["q_fold"]*(mean(w+eps)-mean(w-eps))/(2*eps*ref["inertia"])


def delay(a):
    """Round trip from −1 to the compression turning point and back."""
    lo, hi = -4., -1.
    for _ in range(60):
        c = (lo+hi)/2
        if c**3-3*c+4*a*a-2 < 0:
            lo = c
        else:
            hi = c
    x = (np.arange(25000)+.5)/25000
    y = lo+(-1-lo)*x*x
    return 4*sqrt(3*(-1-lo))*np.mean(1/np.sqrt(y*y+y*lo+lo*lo-3))


def check():
    ref = dict(read(HERE.parent/"20-fold"/"times.csv"))
    projected = {g: coefficient(ref[*g, DELTAS[-1]]) for g in GRIDS}
    delays = {a: delay(a) for a in MAGNITUDES}
    shift = 2*acosh(sqrt(1.5))
    assert isclose(delays[1.], 2*shift)
    trials, tracks = {}, defaultdict(list)
    for k, row in read(HERE/"trials.csv"):
        assert (*k, row["multiple"]) not in trials
        trials[*k, row["multiple"]] = row
    for k, point in read(HERE/"tracks.csv"):
        tracks[*k, point["multiple"]].append(point)
    expected = {(*g, d, s*a) for g in GRIDS for d in DELTAS if g == GRIDS[0] or d == DELTAS[-1]
                for a in MAGNITUDES for s in (-1, 1)}
    assert tracks.keys() == trials.keys() == expected
    for k, r in trials.items():
        d, m = k[-2:]
        t = ref[k[:-1]]
        q = t["q_fold"]+d
        assert abs(r["q_start"]-q) < 1e-10 and abs(r["q_fold"]-t["q_fold"]) < 1e-10
        assert r["max_q_error"] < .0001*d and abs(r["removed"]) < .0002*d
        assert isclose(r["scale"], t["scale"]*sqrt(d))
        assert isclose(r["rate"], t["rate"]*d**.25)
        velocity = projected[k[:4]]
        assert isclose(r["projection"], velocity, rel_tol=1e-7)
        critical = sqrt(8*d/(3*t["curvature"]))*r["rate"]/abs(velocity)
        assert isclose(r["critical"], critical, rel_tol=1e-7)
        assert isclose(r["kick"], m*critical, rel_tol=1e-7)
        assert 0 < r["enter_time"] < r["exit_time"] <= r["last_time"] < 25/r["rate"]
        assert r["center_exit"] == r["charge_exit"] == (-1 if abs(m) < 1 else 1)
        direction = r["center_exit"]
        level = 2 if direction == 1 else -.75
        assert r["exit_time"]-r["stride"] <= r["left_time"] < r["exit_time"]
        assert direction*(r["left_y"]-level) <= 0 < direction*(r["right_y"]-level)
        fraction = (level-r["left_y"])/(r["right_y"]-r["left_y"])
        assert abs(r["left_time"]+r["dt"]*fraction-r["refined_time"]) < 1e-8
        series = tracks[k]
        assert series[0]["time"] == 0 and series[-1]["time"] == r["last_time"]
        assert all(0 < b["time"]-a["time"] <= 10*r["stride"] for a, b in zip(series, series[1:]))
        for point in series:
            assert isclose(point["tau"], r["rate"]*point["time"])
            assert abs((t["center"]-point["center"])/r["scale"]-point["y"]) < 1e-7
            if abs(m) == 1 and d == DELTAS[-1] and point["tau"] <= 3:
                limit = 1-3/cosh((point["tau"]-m*shift)/2)**2
                assert abs(limit-point["y"]) < .007 and abs(limit-point["z"]) < .003
        for col in ("y", "z"):
            entry = next(v["time"] for v in series if v[col] >= -.35)
            finish = next(v for v in series if v["time"] >= entry and not -.75 <= v[col] <= 2)
            assert (finish[col] > 2) == (r["center_exit"] > 0)
            if col == "y":
                assert (entry, finish["time"]) == (r["enter_time"], r["exit_time"])
        if m > 0:
            other = trials[*k[:-1], -m]
            assert isclose(r["energy"], other["energy"], rel_tol=1e-12)
            assert r["min_y"] < -1.75 and other["min_y"] > -1.1
            observed = (r["refined_time"]-other["refined_time"])*r["rate"]
            assert observed > 0
            if d == DELTAS[-1] and m != 1:
                assert abs(observed/delays[m]-1) < .0021
    print("22   Verified 49 matched kicks, the critical current scale and rebound delays")


if __name__ == "__main__":
    check()
