"""Reconstruct forecasts and verify integer conversions independently."""
from collections import defaultdict
import csv
from math import floor, pi, prod
from pathlib import Path

import numpy as np

from carries import forecast, word


HERE = Path(__file__).resolve().parent
SOURCE = HERE if (HERE/"peaks.csv").is_file() else HERE.parent/"61-golden"
RULES = ("round", "linear", "early", "reset", "adaptive")


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def controls():
    u = [.125+3.25*j for j in range(40)]
    for i in range(4, 39):
        assert forecast(3.25, u[:i+1], i-4)[1:] == (int(u[i+1])-int(u[i]),)*4
    u[6:] = [u[5]+(j+1)*7.5 for j in range(34)]
    assert forecast(3.25, u[:6], 1)[-1] != int(u[6])-int(u[5])
    for i in range(9,39):
        assert forecast(3.25, u[:i+1], i-4)[-1] == int(u[i+1])-int(u[i])
    assert word([3]*24, [3]*24) == (0,0,0)
    assert word([100]*24, [100]*24) == (1,1,1)
    assert word([100]*24, [99]*24) == (1,0,0)
    assert word([100]*24, [101]*24) == (1,1,0)


def coding(base, predicted):
    counts = np.zeros(3, int)
    value = 10**40-1
    for start in range(0, 144, 24):
        a, b = [list(map(int, col[start:start+24])) for col in (base, predicted)]
        if min(a) < 2 or prod(a) <= value:
            continue
        counts[0] += 1
        digits = [value//prod(a[:i]) % a[i] for i in range(24)]
        if all(d < r for d,r in zip(digits, b, strict=True)):
            counts[1] += 1
            counts[2] += sum(d*prod(b[:i]) for i,d in enumerate(digits)) == value
    return counts


def check():
    controls()
    trials = read(SOURCE/"trials.csv")
    peaks, forecast_rows = defaultdict(list), defaultdict(list)
    for row in read(SOURCE/"peaks.csv"):
        peaks[int(row["id"]),int(row["stride"]),int(row["window"])].append(row)

    def key(r):
        return int(r["id"]), int(r["stride"]), int(r["window"]), float(r["offset"])

    for row in read(HERE/"forecasts.csv"):
        forecast_rows[key(row)].append(row)
    raw = read(HERE/"scores.csv")
    scores = {(key(r), r["rule"]): r for r in raw}
    expected = {(i,s,w,offset) for i in range(18) for s,w in ((2,80),(2,48),(8,80))
                for offset in (0.,.25)}
    assert forecast_rows.keys() == expected and len(scores) == len(raw) == 540
    assert float(trials[18]["push"]) == 0.
    for case, rows in forecast_rows.items():
        i, stride, width, offset = case
        t = trials[i]
        alpha = float(t["carrier"])/float(t["sigma"])
        assert float(t["minimum"]) > .05 and 0 < float(t["minstep"]) <= float(t["maxstep"]) < .9*pi
        source = peaks[i,stride,width]
        j = sum(float(p["time"]) < 20000 for p in source)
        window = source[j-4:j+145]
        assert len(window) == 149 and len(rows) == 144
        times = np.array([float(p["time"]) for p in window])
        assert np.all((np.diff(times) >= 250) & (np.diff(times) <= 700))
        assert min(float(p["dip"]) for p in window[1:]) >= 2e-7
        u = np.array([float(p["turns"]) for p in window])+offset
        actual = np.diff(np.floor(u[4:])).astype(int)
        assert min(actual) >= 2
        ticks = np.arange(145)
        past = (u[4]-u[0])/4
        recent = (u[4:-1]-u[:-5])/4
        fraction = u[4:-1] % 1
        guesses = np.array([np.full(144,round(alpha)),
                            np.diff(np.floor(u[4]+ticks*alpha)),
                            np.diff(np.floor(u[4]+ticks*past)),
                            np.floor(fraction+alpha), np.floor(fraction+recent)], int)
        for n,r in enumerate(rows):
            assert int(r["j"]) == n and int(r["valid"]) == 1
            assert float(r["start"]) == times[4+n] and float(r["end"]) == times[5+n]
            assert abs(float(r["phase"])-fraction[n]) < 1e-11
            assert abs(float(r["advance"])-(u[5+n]-u[4+n])) < 1e-11
            assert int(r["base"]) == actual[n]
            assert all(int(r[method]) == x for method,x in zip(RULES,guesses[:,n],strict=True))
        for rule, estimate in zip(RULES,guesses,strict=True):
            totals = np.cumsum(estimate-actual)
            prefix = next((j for j,a in enumerate(totals) if a), 144)
            want = (actual.sum(), (actual==estimate).sum(), prefix, totals[-1],
                    abs(totals).max(), *coding(actual,estimate))
            row = scores[case,rule]
            assert float(row["alpha"]) == alpha and int(row["resolved"]) == 1
            fields = "total exact prefix error peak words legal recovered".split()
            assert tuple(int(row[x]) for x in fields) == want
    print("76   Verified 108 ray-count records, 540 forecasts and 3,240 mixed-base conversions")


if __name__ == "__main__":
    check()
