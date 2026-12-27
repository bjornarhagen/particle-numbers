"""Cross-check the nonlinear radial response against the linear prediction."""
import csv
from pathlib import Path

import numpy as np

import modes


HERE = Path(__file__).parent
KEY = "h width dt inner q0 branch"


def read(file, fields):
    data = {}
    with (HERE/file).open() as f:
        for row in csv.DictReader(f):
            r = {k: v if k == "branch" else float(v) for k, v in row.items()}
            assert all(np.isfinite(v) for k, v in r.items() if k != "branch")
            key = tuple(r[k] for k in fields.split())
            assert key not in data
            data[key] = r
    return data


def crossing(t, y, level):
    """First crossing, interpolated linearly in log amplitude."""
    i = np.flatnonzero(y >= level)[0]
    assert i > 0 and y[i-1] > 0
    return np.interp(np.log(level), np.log(y[i-1:i+1]), t[i-1:i+1])


def measure(key, history, mode):
    """Measure the paired response and return predicted and observed delays."""
    t = np.arange(0, 1401, 10)
    times = []
    for k in (.01, .0001):
        y = np.array([(history[*key, k, s]["v_center"]-history[*key, -k, s]["v_center"])
                      /(2*mode["v0"]) for s in t])
        times.append(crossing(t, y, .1))
    rate = mode["rate"]
    slopes = []
    for lower in (.0005, .001, .002):
        a, b = [np.flatnonzero(y >= level)[0] for level in (lower, lower*10)]
        assert b-a >= 20
        fit = np.polyfit(t[a:b], np.log(y[a:b]), 1)
        slopes.append(fit[0])
    assert max(abs(np.array(slopes)/rate-1)) < .004
    assert abs(slopes[1]/rate-1) < .0011
    return slopes[1], np.log(100)/rate, times[1]-times[0]


def check():
    modes.controls()
    main = (.25, 320, .1, 240)
    groups = [(*main, q) for q in (68, 70, 75, 80, 90)]
    groups += [(.25, 320, .05, 240, 80), (.125, 320, .05, 240, 80),
               (.25, 448, .1, 336, 80)]
    predictions = read("modes.csv", KEY)
    starts = read("starts.csv", KEY+" kick")
    history = read("history.csv", KEY+" kick time")
    assert predictions.keys() == {(*g, b) for g in groups for b in ("compact", "diffuse")}
    assert starts.keys() == {(*k, s) for k in predictions for s in (0, -.01, .01, -.0001, .0001)}
    expected = set()
    for key, mode in predictions.items():
        h, width, dt, inner, q0, branch = key
        broad = branch == "diffuse"
        assert np.isclose(mode["omega"], mode["w"]*np.sqrt(1-(mode["w"]*dt/2)**2))
        assert mode["negatives"] == int(broad)
        assert .005 < mode["rate"] < .01 if broad else mode["rate"] == 0
        for k in (0., -.01, .01, -.0001, .0001):
            assert starts[*key, k]["energy"] == starts[*key, -k]["energy"]
            if not k:
                times = range(0, 1001, 100)
            elif not broad:
                times = range(0, 4001, 100)
            else:
                times = [*range(0, 1401, 10), *range(1450, 4001, 50)]
                if abs(k) == .0001:
                    times.extend(range(4100, 40001, 100))
            for t in times:
                expected.add((*key, k, t))
                row = history[*key, k, t]
                assert abs(row["q"]+row["removed"]-q0) < 2e-8
                assert 0 <= row["q12"] <= row["q30"] <= row["q"]+1e-7
                if not k:
                    assert abs(row["v_center"]-mode["v0"]) < 1e-7
                if not broad:
                    assert abs(row["q12"]-history[*key, k, 0]["q12"]) < .2
                if broad and t >= 30000:
                    assert row["q30"] > .85*q0 if k > 0 else row["q30"] < .015*q0
            if broad and k:
                last = history[*key, k, 4000]["q12"]
                assert last > .6*q0 if k > 0 else last < .002*q0
        if broad:
            fitted, prediction, measured = measure(key, history, mode)
            assert abs(measured-prediction) < .6
            if __name__ == "__main__" and key[:4] == main and q0 == 80:
                print(f"17   Q=80 growth {mode['rate']:.7f} predicted, {fitted:.7f} measured. "
                      f"Delay {prediction:.1f} predicted, {measured:.1f} measured")
    assert history.keys() == expected
    print("17   Verified 80 radial releases, mode counts, charge, growth rates and delays")


if __name__ == "__main__":
    check()
