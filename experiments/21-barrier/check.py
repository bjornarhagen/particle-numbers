"""Check first excursions, matched launch charge and the near-fold limit."""
from collections import defaultdict
import csv
from math import asin, cosh, isclose, isfinite, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).parent
BASE = (.25, 192, .1, 0.)
GRIDS = (BASE, (.25, 192, .05, 0.), (.125, 192, .05, 0.), (.25, 320, .1, .6))
DELTAS = tuple(16.**-i for i in range(1, 6))


def table(path):
    with path.open() as f:
        for raw in csv.DictReader(f):
            r = {k: float(v) if v else None for k, v in raw.items()}
            assert all(isfinite(v) for k, v in r.items() if v is not None)
            # The shorter trajectory table rounds the smallest exact power of two.
            delta = min(DELTAS+(1.,), key=lambda x: abs(x-r["delta"]))
            assert isclose(r["delta"], delta, rel_tol=1e-12)
            yield (*[r[k] for k in ("h", "width", "dt", "damping")], delta), r


def bracket(rows):
    return (max(k for k, r in rows.items() if r["center_exit"] == -1),
            min(k for k, r in rows.items() if r["center_exit"] == 1))


def exit_time(ratio, n):
    """Scaled travel time in the cubic potential, with turning points removed."""
    x = (np.arange(n)+.5)/n
    start = -sqrt(ratio)
    if ratio > 4:
        y = start+(2-start)*x*x
        return 2*sqrt(3*(2-start))*np.mean(1/np.sqrt(y*y+start*y+ratio-3))
    assert 3 < ratio < 4
    turn = (-start-sqrt(12-3*ratio))/2
    other = (-start+sqrt(12-3*ratio))/2

    def to_turn(a):
        angle = asin(sqrt((turn-a)/(turn-start)))
        y = turn-(turn-start)*np.sin(angle*x)**2
        return 2*sqrt(3)*angle*np.mean(1/np.sqrt(other-y))

    return to_turn(start)+to_turn(-.5)


def check():
    ref = dict(table(HERE.parent/"20-fold"/"times.csv"))
    trials, tracks = defaultdict(dict), defaultdict(list)
    for k, r in table(HERE/"trials.csv"):
        assert r["ratio"] not in trials[k]
        trials[k][r["ratio"]] = r
    for k, row in table(HERE/"tracks.csv"):
        tracks[k, row["ratio"]].append(row)
    assert trials.keys() == {(*grid, delta) for grid in GRIDS for delta in DELTAS
                             if grid == BASE or delta in (DELTAS[1], DELTAS[-1])}
    assert tracks.keys() == {(k, ratio) for k in trials for ratio in (3.5, 4., 4.5)}
    fixed = [3.5, 4., 4.5]+[4+s*2.**(-j) for j in (3, 5, 7, 9) for s in (-1, 1)]
    limits = {r: exit_time(r, 50000) for r in fixed if r != 4}
    assert all(abs(exit_time(r, 25000)-t) < 1e-7 for r, t in limits.items())
    for k, rows in trials.items():
        d = k[-1]
        q = ref[k]["q_fold"]
        assert len(rows) == len(fixed)+4
        chosen = {j: rows[j] for j in fixed}
        for _ in range(4):
            a, b = bracket(chosen)
            assert a < b
            chosen[(a+b)/2] = rows[(a+b)/2]
        assert chosen.keys() == rows.keys()
        a, b = bracket(rows)
        assert 4 <= a < b < 4.25
        if d == DELTAS[-1]:
            assert b < 4.001
        for ratio, r in rows.items():
            assert abs(r["q_fold"]-q) < 1e-10
            assert abs(r["q_prepared"]-q-ratio*d) < 1e-10
            assert abs(r["q_launch"]-q-d) < 1e-10
            assert r["max_q_error"] < .0001*d
            assert abs(r["removed"]) < .0002*d
            assert isclose(r["rate"], ref[k]["rate"]*d**.25)
            assert isclose(r["scale"], ref[k]["scale"]*sqrt(d))
            assert abs(r["y0"]+sqrt(ratio)) < .03
            assert 0 < r["entry_time"] < r["exit_time"] <= r["last_time"]
            assert r["last_time"]*r["rate"] < 25
            assert r["center_exit"] == r["charge_exit"]
            if d == DELTAS[-1] and ratio in limits:
                assert (ratio > 4) == (r["center_exit"] > 0)
                error = abs(r["exit_time"]*r["rate"]/limits[ratio]-1)
                assert error < (.003 if abs(ratio-4) >= 1/32 else .023)
            if ratio <= a:
                assert r["center_exit"] == -1 and r["half_time"] is None
                assert 0 < r["y_peak"] < 1.1
            else:
                assert r["center_exit"] == 1 and r["half_time"] == r["last_time"]
                assert r["y_peak"] > 2
            if ratio in (3.5, 4., 4.5):
                series = tracks[k, ratio]
                assert series[0]["time"] == 0 and series[-1]["time"] == r["last_time"]
                assert all(x["time"] < y["time"] for x, y in zip(series, series[1:]))
                for col in ("y", "z"):
                    final = series[-1][col]
                    assert final < -.5 if r["center_exit"] < 0 else final > 2
                for point in series:
                    assert isclose(point["tau"], point["time"]*r["rate"])
                    y = (ref[k]["center"]-point["center"])/r["scale"]
                    assert abs(point["y"]-y) < 1e-7
                    if ratio == 4 and point["tau"] <= 3 and d == DELTAS[-1]:
                        prediction = 1-3/cosh(point["tau"]/2)**2
                        assert max(abs(point[c]-prediction) for c in ("y", "z")) < .001
    bounds = [bracket(trials[*BASE, d]) for d in DELTAS]
    assert all(b1 < a0 for (a0, _), (_, b1) in zip(bounds, bounds[1:]))
    print("21   Verified 165 first excursions, 40 timing predictions and the critical trajectory")


if __name__ == "__main__":
    check()
