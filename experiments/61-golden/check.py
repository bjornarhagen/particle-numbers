"""Audit the center traces and compare measured turns and near returns."""
from collections import defaultdict
import csv
from math import asin, isfinite, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
G = (3-sqrt(5))/2
TARGETS = (G, 1-G, 3/8, 5/13, sqrt(2)-1)
DIFFERENCE = abs(G-55/144)
PROBES = ((2, 80), (2, 48), (8, 80))
FIB = (8, 13, 21, 34, 55, 89, 144)
LABELS = (.982, .983, .984, .985, .986)


def distance(turns):
    return abs(turns-np.rint(turns))


def returns(angles):
    """Miss from a full turn, measured from the initial peak at every lag."""
    miss = distance(angles[1:]-angles[0])
    records = np.flatnonzero(miss < np.minimum.accumulate(np.r_[np.inf, miss[:-1]]))+1
    return miss, tuple(map(int, records))


def replay(z, dt=8, window=80):
    """Independent adjacent complex products and a direct cosine smoother."""
    advance = dt+np.angle(z[1:]*np.conj(z[:-1])*np.exp(-1j*dt))
    phase = np.r_[np.angle(z[0]), advance].cumsum()/(2*pi)
    k = window//dt
    weights = 1+np.cos(pi*np.arange(-k, k+1)/k)
    blocks = np.lib.stride_tricks.sliding_window_view(abs(z), 2*k+1)
    y = (blocks*weights).sum(axis=1)/weights.sum()
    mx = np.flatnonzero((np.diff(y)[:-1] > 0) & (np.diff(y)[1:] <= 0))+1
    rise, fall = y[mx]-y[mx-1], y[mx]-y[mx+1]
    tick = mx+k
    times = tick+(rise-fall)/(2*(rise+fall))
    value = y[mx]+(rise-fall)**2/(8*(rise+fall))
    angle = np.interp(times, np.arange(len(phase)), phase)
    dips = [min(a, b)-y[i:j+1].min() for a,b,i,j in zip(value, value[1:], mx, mx[1:])]
    return np.column_stack((tick, times*dt, value, angle, np.r_[0., dips]))


def controls():
    for fraction in (G, 55/144):
        theory = np.arange(145)*fraction
        miss, records = returns(theory)
        if fraction == G:
            assert records[-7:] == FIB
        else:
            # For 55/144 the distances at 55 and 89 are both 1/144.
            assert records[-6:] == FIB[:-2]+(144,)
            assert abs(miss[54]-miss[88]) < 1e-12
        assert abs(miss[-1]-(144*DIFFERENCE if fraction == G else 0)) < 1e-12
        for dt, window in PROBES:
            t = np.arange(0, 110001, dt)
            carrier = .985
            z = (.27+.0001*np.cos(t*carrier/(64+fraction)))*np.exp(1j*t*carrier)
            samples = replay(z, dt, window)[:145, 3]
            residual = samples[-1]-samples[0]-144*(64+fraction)
            assert abs(residual) < 144*DIFFERENCE/2


def load():
    trials, history, peaks = {}, defaultdict(list), defaultdict(list)
    with (HERE/"trials.csv").open() as f:
        for r in csv.DictReader(f):
            i = int(r["id"])
            assert i not in trials
            trials[i] = {k: (float(v) if v else None) for k,v in r.items()}
            assert all(v is None or isfinite(v) for v in trials[i].values())
    with (HERE/"series.csv").open() as f:
        for r in csv.DictReader(f):
            z = history[int(r["id"])]
            assert int(r["time"]) == 8*len(z)
            z.append(complex(float(r["real"]), float(r["imag"])))
    with (HERE/"peaks.csv").open() as f:
        for r in csv.DictReader(f):
            key = int(r["id"]), (int(r["stride"]), int(r["window"]))
            assert bool(r["dip"]) == bool(peaks[key])
            peaks[key].append([float(r[k] or 0) for k in ("tick", "time", "magnitude", "turns", "dip")])
    assert trials.keys() == history.keys() == set(range(19))
    assert set(peaks) <= {(i, probe) for i in trials for probe in PROBES}
    return trials, history, {k: np.array(v) for k,v in peaks.items()}


def audit(trials, history, peaks):
    specs = [(h, 448, w, .0002, 0.) for h in (.25, .125) for w in LABELS]
    for w in (.983, .985):
        specs.extend([(.25, 448, w, -.0002, 0.), (.25, 448, w, .0008, 0.),
                      (.25, 704, w, .0002, 0.), (.25, 448, w, .0002, .01)])
    specs.append((.25, 448, .984, 0., 0.))
    for i, r in trials.items():
        h, radius, w, push, extra = specs[i]
        assert tuple(r[k] for k in "h radius w push second".split()) == specs[i]
        d = .4*h
        assert r["dt"] == d and r["end"] == (20000 if i == 18 else 110000)
        assert abs(r["carrier"]-2*asin(w*d/2)/d) < 1e-12
        assert 67 < r["q"] < 72 and 0 < r["sigma"] < 2*asin(d/2)/d-r["carrier"]
        assert abs(r["q"]-r["launch"]) < 1e-8
        assert abs(r["remaining"]+r["absorbed"]-r["q"]) <= r["error"] < 1e-7*r["q"]
        if extra:
            assert abs(r["before"]-r["after"]) < 1e-10
        else:
            assert r["before"] is r["after"] is None
        z = np.array(history[i])
        assert np.isfinite(z).all() and 8*(len(z)-1) == r["end"]
        assert .05 <= r["minimum"] <= abs(z).min()+1e-13
        assert 0 < r["minstep"] <= r["maxstep"] < .9*pi and r["alias"] < 1e-5
        assert r["swing"] >= np.ptp(abs(z))-1e-13
        if i == 18:
            assert r["swing"] < 2e-7
        for probe, field in zip(PROBES, ("dense", "short", "sparse")):
            events = peaks.get((i, probe), [])
            assert len(events) == r[field]
            if len(events):
                assert np.isfinite(events).all() and np.all(np.diff(events[:, 1]) > 0)
                assert np.max(abs(events[:, 0]-events[:, 1]/probe[0])) <= .50000001
        if i != 18:
            actual = peaks[i, PROBES[-1]]
            recomputed = replay(z)
            assert np.array_equal(recomputed[:, 0], actual[:, 0])
            assert np.max(abs(recomputed[:, 1]-actual[:, 1])) < .0001
            assert np.max(abs(recomputed[:, 3]-actual[:, 3])) < .00002
            np.testing.assert_allclose(recomputed[:, (2,4)], actual[:, (2,4)], atol=1e-12, rtol=0)
    for grid in (0, 5):
        assert np.all(np.diff([trials[i]["q"] for i in range(grid, grid+5)]) < 0)
    for i, j in ((1, 13), (3, 17)):
        assert history[i][:5250] == history[j][:5250]  # t < 42,000
    for p in PROBES:
        assert peaks[18, p][:, 4].max() < 2e-7
    # On a checkout, compare the reference forecasts with the earlier
    # radius-128 solves. That table is absent in standalone replay folders.
    prior = HERE.parent/"37-spectrum"/"modes.csv"
    if prior.is_file():
        with prior.open() as f:
            previous = {(float(r["h"]), float(r["dt"]), float(r["w"])): r
                        for r in csv.DictReader(f) if float(r["width"]) == 128}
        for i in (0, 2, 4, 5, 7, 9):
            r = trials[i]
            old = previous[r["h"], r["dt"], r["w"]]
            assert abs(r["q"]-float(old["q"])) < 1e-7
            assert abs(r["sigma"]-float(old["frequency"])) < 1e-9


def window(events, count, first=20000, stop=np.inf, early=False):
    part = events[(events[:, 1] >= first) & (events[:, 1] < stop)]
    section = part[:count+1] if early else part[-count-1:]
    intervals = np.diff(section[:, 1])
    if (len(intervals) != count or np.any((intervals < 250) | (intervals > 700))
            or np.any(section[1:, 4] < 2e-7)):
        return None
    return section[:, 3]


def mean(angles):
    return (angles[-1]-angles[0])/(len(angles)-1) if angles is not None else np.nan


def judge(trials, peaks, details):
    means = {}
    for i in range(18):
        tr = trials[i]
        theory = tr["carrier"]/tr["sigma"]
        for probe in PROBES:
            events = peaks[i, probe]
            for n in ((36,) if tr["second"] else (144, 36)):
                a = window(events, n, first=62000 if tr["second"] else 20000)
                measured = mean(a)
                means[i, probe, n] = measured
                if details and probe == PROBES[0]:
                    if a is None:
                        print(i, n, "unresolved")
                        continue
                    miss, records = returns(a)
                    print(f"{i:2} {n:3}  Q {tr['q']:.5f} predicted {theory:.6f} measured {measured:.6f} "
                          f"angle {360*(measured%1):.5f} error {360*(measured-theory):.4f} "
                          f"SD {360*np.std(np.diff(a)):.4f} last miss {360*miss[-1]:.3f} "
                          f"records {records}")

    reference = [(i, p, n) for i in range(10) for p in PROBES for n in (144, 36)]
    for label, include in (("all", range(10)), ("held out", (1, 3, 6, 8))):
        angles = np.array([means[k] for k in reference if k[0] in include])
        pred = np.array([trials[i]["carrier"]/trials[i]["sigma"] for i,p,n in reference if i in include])
        if details:
            print(label, "max unwrapped forecast error (deg)", 360*np.max(abs(angles-pred)))
            print(label, "min and max circular errors (deg)")
            for target in TARGETS:
                delta = 360*distance(angles-target)
                print(target, delta.min(), delta.max())
        if label == "all":
            model = bool(np.all(360*abs(angles-pred) < 2))
            common = any(np.all(360*distance(angles-x) < 2) for x in (G, 1-G))
    for i in range(5):
        group = [(j, p) for j in (i, i+5) for p in PROBES]
        ensemble = np.array([means[j, p, 144] for j, p in group])
        spread = np.ptp(ensemble)
        total = distance(144*(ensemble[:, None]-ensemble)).max()
        periods = [(peaks[k][-1, 1]-peaks[k][-145, 1])/144 for k in group]
        resolved = spread < DIFFERENCE/2 and total < 144*DIFFERENCE/2
        assert not resolved
        if details:
            print(i, "step spread and max 144-cycle circular separation (deg)",
                  spread*360, total*360, "resolved", resolved,
                  "period spread, equivalent timing separation",
                  np.ptp(periods), 2*pi*DIFFERENCE/trials[i]["carrier"])
    for probe in PROBES:
        ranks = [returns(window(peaks[i, probe], 144))[1] for i in range(10)]
        assert [sum(n in series for series in ranks) for n in FIB] == [0, 3, 0, 0, 0, 0, 0]
    if details:
        print("Exact 144-cycle miss for golden, degrees", 360*144*DIFFERENCE)
        for target in (G, 55/144):
            miss, records = returns(target*np.arange(145))
            print("synthetic", target, "records", records,
                  "Fibonacci misses", [round(float(360*miss[j-1]), 6) for j in FIB])
    return model, common


def recovery(peaks, details):
    outcomes = []
    for control, pushed in ((1, 13), (3, 17)):
        for probe in PROBES:
            def evaluate(i):
                events = peaks[i, probe]
                return np.array([mean(window(events, 36, 20000, 42000)),
                                 mean(window(events, 8, 42000, early=True)),
                                 mean(window(events, 36, 62000))])

            x, y = evaluate(control), evaluate(pushed)
            gaps = 360*np.array([y[1]-x[1], y[2]-x[2], y[2]-y[0]])
            state = "inconclusive"
            if np.isfinite(gaps).all() and abs(gaps[0]) > 5:
                state = "recovered" if max(abs(gaps[1:])) < 2 else "displaced"
            outcomes.append(state)
            if details:
                print("Second push", pushed, probe, "early vs control, late vs control, late vs before (deg)",
                      *gaps, state)
        if details:
            for n in (24, 48, 72):
                alt = mean(window(peaks[pushed, PROBES[0]], n, 62000))
                before = mean(window(peaks[pushed, PROBES[0]], 36, 20000, 42000))
                base = mean(window(peaks[control, PROBES[0]], n, 62000))
                print("Exploratory late window", n, "vs before and vs control (deg)",
                      360*(alt-before), 360*(alt-base))
    return outcomes


def main(details):
    controls()
    trials, history, peaks = load()
    audit(trials, history, peaks)
    model, common = judge(trials, peaks, details)
    outcomes = recovery(peaks, details)
    assert model and not common and outcomes == ["recovered"]*3+["displaced"]*3
    print(f"61   19 cloud histories. Frequency forecast passes {model}. "
          f"Common golden step {common}. Recovery {outcomes.count('recovered')}/6 probe comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable validation")
    main("--details" in sys.argv)
