"""Reconstruct the two clocks. Check the rate without using the e-fold interval."""
from collections import defaultdict
import csv
from math import acosh, exp, isclose, isfinite, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
KEY = "h width dt delta epsilon"
GRIDS = ((1, 40, .4), (1, 40, .2), (1, 56, .4), (.75, 40.5, .3))


def read(path, fields):
    with path.open() as f:
        for row in csv.DictReader(f):
            r = {k: (x if k == "branch" else float(x)) for k, x in row.items() if x}
            assert all(isfinite(v) for k, v in r.items() if k != "branch")
            yield tuple(r[k] for k in fields.split()), r


def record(path, fields):
    out = {}
    for key, row in read(path, fields):
        assert key not in out
        out[key] = row
    return out


def passages(t, values, level):
    above = np.flatnonzero(values >= level)
    below = np.flatnonzero(values < -level)
    down = np.flatnonzero((values[:-1] > 0) & (values[1:] <= 0))
    times = []
    j = 0
    while np.any(above >= j):
        begin = above[above >= j][0]
        if not np.any(below > begin):
            break
        finish = below[below > begin][0]
        i = down[(down >= begin) & (down < finish)]
        assert i.size
        offset = (t[i+1]-t[i])*values[i]/(values[i]-values[i+1])
        times.append(np.mean(t[i]+offset))
        j = finish+1
    return times


def growth(t, x, lag):
    # Pure growing and decaying exponentials at the same rate both obey
    # x(t+L)+x(t−L) = 2 cosh(rate L) x(t), for arbitrary coefficients.
    z = x[lag:-lag]
    return acosh(((x[2*lag:]+x[:-2*lag])@z)/(2*(z@z)))/t[lag]


def check():
    clocks = record(HERE/"times.csv", KEY)
    starts = record(HERE/"starts.csv", KEY+" branch")
    folds = record(HERE.parent/"23-cube"/"profiles.csv", "h width dt delta branch")
    series = defaultdict(list)
    for key, row in read(HERE/"series.csv", KEY+" branch"):
        series[key].append(row)
    # Use the same precision as the three tables for the smallest offset.
    expected = {(*GRIDS[0], float(f"{4.**-j:.16g}"), .0004) for j in range(1, 13)}
    expected.update((*GRIDS[0], 4.**-j, .0002) for j in (2, 5, 8))
    expected.update((*grid, 4.**-j, .0004) for grid in GRIDS[1:] for j in (2, 4, 6, 8))
    expected.add((*GRIDS[-1], 4.**-9, .0004))
    assert clocks.keys() == expected
    assert series.keys() == starts.keys() == {(*k, b) for k in expected for b in ("compact", "diffuse")}
    for key, rows in series.items():
        h, width, dt, d, e, branch = key
        launch = starts[key]
        fold = folds[h, width, dt, 0, "fold"]
        clock = clocks[key[:-1]]
        assert isclose(clock["coefficient"], fold["rate"])
        assert isclose(clock["q_fold"], fold["q"])
        assert isclose(launch["shift"], e*sqrt(2*d/fold["curvature"]))
        assert (launch["w"] < fold["w"]) == (branch == "compact")
        assert abs(launch["q_target"]-(fold["q"]+d)) < 1e-9
        assert launch["max_error"] < 1e-9
        for k in ("q_low", "q_high"):
            assert abs(launch[k]-launch["q_target"]) < 1e-9
        t = np.array([r["time"] for r in rows])
        assert t[0] == 0 and np.allclose(np.diff(t), max(1, round(2/d**.25/dt))*dt)
        assert t[-1] >= (1300 if branch == "compact" else 500)/d**.25-1e-8
        for field, name, suffix in (("v", "amplitude", ""), ("inner", "interior", "12")):
            a, b = field+"_low", field+"_high"
            x = np.array([r[name] for r in rows])
            assert launch[a] == rows[0][a] > rows[0][b] == launch[b]
            observed = np.array([r[a]-r[b] for r in rows])/(launch[a]-launch[b])
            np.testing.assert_allclose(x, observed, rtol=3e-7, atol=3e-7)
            period = clock["period"+suffix]
            if branch == "compact":
                down = passages(t, x, .3)
                assert isclose(down[1]-down[0], period)
                for guard in (.1, .5):
                    np.testing.assert_allclose(passages(t, x, guard)[:2], down[:2])
                if field == "v":
                    up = passages(t, -x, .3)
                    assert isclose(2*(up[0]-down[0]), clock["twice_half"])
            else:
                hits = []
                for label, level in (("ten", 10), ("ten_e", 10*exp(1))):
                    i = np.flatnonzero(x >= level)[0]
                    time = np.interp(np.log(level), np.log(x[i-1:i+1]), t[i-1:i+1])
                    assert isclose(time, clock[label+suffix])
                    hits.append(time)
                span = hits[1]-hits[0]
                rate = (acosh(10*exp(1))-acosh(10))/span
                assert isclose(rate, clock["growth"+suffix])
                assert isclose(rate*period, clock["ratio"+suffix])
                if field == "v":
                    assert isclose(period/span, clock["raw_ratio"])
                if d <= 4**-8:
                    assert abs(rate*period-2*pi) < .013
                    for lag in (64, 80, 96):
                        assert abs(period*(growth(t, x, lag)-rate)) < .002
    for grid in GRIDS:
        rows = sorted((k[3], r["ratio"]) for k, r in clocks.items()
                      if k[:3] == grid and k[4] == .0004 and k[3] >= 4**-10)
        assert all(2*pi > a > b for (_, a), (_, b) in zip(rows, rows[1:]))
    closest = sorted((k[3], r["ratio"]) for k, r in clocks.items() if k[3] < 4**-10)
    assert 6.281 < closest[0][1] < 2*pi < closest[1][1] < 6.285
    for key, row in clocks.items():
        if key[-1] == .0002:
            assert abs(clocks[*key[:4], .0004]["ratio"]-row["ratio"]) < .0001
    print(f"31   Verified {len(clocks)} timing comparisons, two responses and independent exponential rates")


if __name__ == "__main__":
    check()
