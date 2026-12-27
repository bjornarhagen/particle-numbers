"""Check the speed sets, detectors, windows, delays and sensitivity to resolution."""
from collections import Counter, defaultdict
from itertools import groupby
from math import isclose, isfinite, sqrt
from pathlib import Path
import csv

import numpy as np


HERE = Path(__file__).resolve().parent
MAIN = (.125, .025, 160, 240)
FINE = (.0625, .0125, 160, 240)
WIDE = (.125, .025, 224, 240)
LATER = (.125, .025, 256, 420)


def read(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            r = {k: float(x) for k, x in row.items()}
            assert all(isfinite(x) for x in r.values()) and r["half_gap"] == 8
            yield tuple(r[k] for k in ("h", "dt", "width", "duration")), r


def outcome(r):
    return r["hits"] if r["reached"] == 3 else 0


def key(r):
    return round(r["speed"]*10**7)


def check():
    scans, traces = defaultdict(dict), defaultdict(list)
    for grid, r in read("scan.csv"):
        h, dt, width, limit = grid
        speed = key(r)
        assert speed not in scans[grid] and speed/1e7 == r["speed"]
        scans[grid][speed] = r
        assert abs(r["energy"]*sqrt(1-r["speed"]**2)*3/8-1) < 6e-8
        assert 0 <= r["error"] < (.00014 if dt == .05 else .000009 if dt == .025 else 6e-7)
        hits = int(r["hits"])
        assert hits >= 1 and hits == r["hits"]
        prior = 0
        for j in range(1, 6):
            t = r[f"hit{j}"]
            if j <= hits:
                assert prior < t <= r["last"]
                prior = t
            else:
                assert not t
        assert r["reached"] in (0, 1, 2, 3)
        for j in range(4, 7):
            t = r[f"t{j}"]
            if j-3 <= r["reached"]:
                assert prior < t <= r["last"]
                prior = t
            else:
                assert not t
        if outcome(r):
            assert 0 <= r["last"]-r["t6"] <= dt and r["last"] <= limit
        else:
            assert r["last"] == limit
    basic = set(range(1800000, 2700001, 1000))
    dense = (set(range(1800000, 2700001, 250)) | set(range(1875000, 1935001, 25))
             | set(range(1878000, 1888001, 5)))
    assert scans.keys() == {MAIN, FINE, WIDE, LATER, (.125, .05, 160, 240),
                            (.125, .0125, 160, 240), (.0625, .025, 160, 240)}
    for grid, data in scans.items():
        target = dense if grid in (MAIN, FINE) else basic
        assert list(data) == sorted(target)[::10 if grid == WIDE else 1]
        diff = Counter((outcome(scans[MAIN][v]), outcome(r)) for v, r in data.items()
                       if outcome(scans[MAIN][v]) != outcome(r))
        if grid == WIDE:
            assert not diff
        if grid == LATER:
            assert diff == {(0, 1): 4, (0, 2): 5, (0, 3): 2}
        if grid == FINE:
            assert sum(diff.values()) == 543
    summaries = iter(read("peaks.csv"))
    for grid, data in scans.items():
        intervals = []
        for count, seq in groupby(data.values(), outcome):
            if count != 2:
                continue
            part = list(seq)
            g, r = next(summaries)
            assert g == grid and len(part) == r["samples"]
            a, b = part[0], part[-1]
            assert (a["speed"], b["speed"]) == (r["first"], r["last"])
            median = part[len(part)//2]
            assert r["middle"] == median["speed"]
            assert isclose(r["interval"], median["hit2"]-median["hit1"])
            assert isclose(r["outgoing"], 2/(median["t6"]-median["t4"]))
            if len(part) >= 5:
                # Equal weight per window. Select by speed even when spacing changes.
                center = min(part, key=lambda t: (abs(2*key(t)-key(a)-key(b)), -key(t)))
                intervals.append(center["hit2"]-center["hit1"])
        if grid in (MAIN, FINE):
            slope = np.polyfit(np.arange(len(intervals)), intervals, 1)[0]
            assert (len(intervals), round(slope, 3)) == ((12, 3.731) if grid == MAIN else (13, 3.721))
            onset = min(v for v, r in data.items() if outcome(r) == 1)
            assert onset == (2606000 if grid == MAIN else 2606250)
            assert all(outcome(r) == 1 for v, r in data.items() if v >= onset)
    assert next(summaries, None) is None
    for grid, r in read("events.csv"):
        assert grid == MAIN
        traces[key(r)].append(r)
    assert traces.keys() == {1884000, 1988000, 2130000, 2264000, 2400000, 2650000}
    for speed, rows in traces.items():
        r = scans[MAIN][speed]
        armed, hits = True, []
        assert len(rows) == 1+int(round(40*r["last"]))//4
        for i, t in enumerate(rows):
            assert t["time"] == i/10
            if armed and i and rows[i-1]["field"] > 0 >= t["field"]:
                hits.append(t["time"])
                armed = False
            if t["field"] > .5:
                armed = True
        assert len(hits) == r["hits"]
        for j, t in enumerate(hits[:5], 1):
            assert abs(t-r[f"hit{j}"]) < .101
    print("29   Verified 18,417 wall collisions, passage times, two-hit windows and grid tests")


if __name__ == "__main__":
    check()
