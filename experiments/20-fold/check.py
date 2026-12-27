"""Reconstruct crossing times and check the fold prediction without fitting."""
import csv
from collections import defaultdict
from math import gamma, isclose, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).parent
GRIDS = ((.25, 192, .1, 0.), (.25, 192, .05, 0.), (.125, 192, .05, 0.), (.25, 320, .1, .6))
STEPS = tuple(16.**(-i) for i in range(6))


def read(file):
    with (HERE/file).open() as f:
        for d in csv.DictReader(f):
            r = {k: float(v) for k, v in d.items()}
            assert all(np.isfinite(v) for v in r.values())
            yield tuple(r[k] for k in ("h", "width", "dt", "damping", "delta")), r


def check():
    samples = defaultdict(dict)
    for key, r in read("samples.csv"):
        t = r["time"]
        assert t.is_integer() and t not in samples[key]
        samples[key][t] = r
    times = {}
    for key, r in read("times.csv"):
        assert key not in times
        times[key] = r
    assert samples.keys() == times.keys() == {(*grid, d) for grid in GRIDS for d in STEPS}
    # Independent midpoint integration in a nonsingular variable.
    x = (np.arange(50000)+.5)/50000
    limits = [2*np.sqrt(b)*np.mean(1/np.sqrt(1+b*b*x**4/3)) for b in (.5, 1., 2.)]
    infinite = 3**.25*gamma(.25)**2/(2*sqrt(pi))
    assert abs(infinite-4.88019900174) < 1e-10
    for grid in GRIDS:
        prior = None
        for delta in STEPS:
            k = (*grid, delta)
            r = times[k]
            h, width, dt, damping = grid
            q = r["q_fold"]-delta
            assert abs(r["q_start"]-q) < 1e-11
            assert r["max_q_error"] < 3e-5*delta and abs(r["sink_at_unit"]) < 3e-5*delta
            assert r["w_compact"] < r["w"] < r["w_diffuse"]
            assert 66.6 < r["q_fold"] < 66.9 and r["derivative"] < 0
            assert r["curvature"] > 0 and r["inertia"] > 0
            rate = (2*r["curvature"]/(1-(r["w"]*dt/2)**2)/r["inertia"]**2)**.25
            scale = -r["derivative"]*sqrt(2/r["curvature"])
            assert isclose(rate, r["rate"]) and isclose(scale, r["scale"])
            lam, s = rate*delta**.25, scale*sqrt(delta)
            assert isclose(r["prediction"]*lam, limits[1])
            center = r["center"]
            trial = samples[k]
            assert isclose(trial[0]["amplitude"], center)
            assert all(t in trial for t in range(0, int(r["half_drop"])+1, 20))
            for point in trial.values():
                assert abs(point["q"]+point["sink"]-q) < 3e-5*delta
                if not damping:
                    assert point["sink"] == 0
            levels = (s/2, s, 2*s, center/4, center/2)
            fields = "half_time unit_time twice_time quarter_drop half_drop".split()
            for drop, name in zip(levels, fields):
                threshold = center-drop
                t = min(t for t, point in trial.items() if point["amplitude"] <= threshold)
                a, b = trial[t]["previous"], trial[t]["amplitude"]
                assert a > threshold >= b
                assert abs(t-1+(a-threshold)/(a-b)-r[name]) < 1e-5
            if prior:
                assert isclose(prior["prediction"]*2, r["prediction"])
                for field, limit in zip(fields[:2]+fields[3:], limits[:2]+[infinite]*2):
                    assert abs(r[field]*lam-limit) < abs(prior[field]*2*lam-limit)
            prior = r
            if delta == STEPS[-1]:
                assert abs(r["growth"]/lam-1) < .0002
                assert abs(r["gap_half"]/s-1) < 1e-6
                assert abs(r["unit_time"]/r["prediction"]-1) < .0001
                for field, limit in zip(fields[:3], limits):
                    assert abs(r[field]*lam/limit-1) < .0002
                assert abs(r["quarter_drop"]*lam/infinite-1) < .011
                assert abs(r["half_drop"]*lam/infinite-1) < .003
    print("20   Verified 24 releases, five timing criteria and the fold scaling")


if __name__ == "__main__":
    check()
