"""Reconstruct sampled bands and the two predictions made without recentering."""
import csv
from itertools import groupby
from math import isfinite
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
STEPS = (.125, .0625, .03125)


def table(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            r = {key: float(x) for key, x in row.items()}
            assert all(isfinite(x) for x in r.values())
            assert r["dt"] == r["h"]/5
            yield r


def brackets(r):
    left, a, b, right = (r[k] for k in ("outside_low", "low", "high", "outside_high"))
    assert left < a < b < right and max(a-left, right-b) <= 1e-10
    return a, b


def passage(r):
    assert r["outcome"] == (r["hits"] if r["reached"] == 3 else 0)
    assert bool(r["t6"]) == bool(r["outcome"]) and 0 <= r["t6"] <= 240


def check():
    anchors = list(table("anchors.csv"))
    scans = list(table("scan.csv"))
    limits = list(table("bands.csv"))
    assert [r["h"] for r in anchors] == list(STEPS)
    assert len(scans) == 7383 and len(limits) == 12
    offsets = sorted(set(range(-620000, -479999, 200)) | set(range(-595000, -566999, 40))
                     | set(range(-592000, -575999, 10)))
    widths, edges, prior = {}, {}, None
    for anchor, changes, error in zip(anchors, (0, 58, 10), (8e-6, 5e-7, 3.1e-8)):
        h = anchor["h"]
        a, b = brackets(anchor)
        assert .1882 < a < .18855 < b < .1889 and anchor["midpoint"] == (a+b)/2
        rows = [r for r in scans if r["h"] == h]
        assert [r["offset"] for r in rows] == offsets
        for r in rows:
            assert abs(r["speed"]-anchor["midpoint"]-r["offset"]*1e-9) < 1e-15
            assert 0 <= r["error"] < error
            passage(r)
            hits = [r[f"hit{i}"] for i in range(1, 6) if i <= r["hits"]]
            assert 0 < min(hits) and max(hits) < (r["t6"] or 240)
            assert all(a < b for a, b in zip(hits, hits[1:]))
        if prior:
            assert sum(r["outcome"] != s["outcome"] for r, s in zip(prior, rows)) == changes
        prior = rows
        best = {}
        for tag, group in groupby(enumerate(rows), lambda t: t[1]["outcome"]):
            indexes = [i for i, _ in group]
            i, j = indexes[0], indexes[-1]
            if tag and 0 < i < j < len(rows)-1:
                span = offsets[j]-offsets[i]
                if tag not in best or best[tag][0] < span:
                    best[tag] = (span, i, j)
        assert set(best) == {4, 5, 6, 7}
        for tag, (_, i, j) in best.items():
            r, = [x for x in limits if x["h"] == h and x["outcome"] == tag]
            assert (r["first"], r["last"], r["samples"]) == (offsets[i], offsets[j], j-i+1)
            lo, hi = brackets(r)
            assert rows[i-1]["speed"] <= lo <= rows[i]["speed"]
            assert rows[j]["speed"] <= hi <= rows[j+1]["speed"]
            widths[h, tag] = hi-lo
            edges[h, tag] = lo, hi
        assert widths[h, 4] > widths[h, 5] > widths[h, 6] > widths[h, 7]
        assert 2.86e-8 < widths[h, 7] < 2.90e-8

    tests = list(table("forecast.csv"))
    assert len(tests) == 40
    for h in (.015625, .0078125):
        # Interpolate in powers of h². The h² coefficient is constrained to zero.
        A = np.array([[1, x**4, x**6] for x in (1, .5, .25)])
        weights = np.linalg.solve(A.T, [1, (8*h)**4, (8*h)**6])
        for tag in (4, 5, 6, 7):
            a, b = weights@np.array([edges[step, tag] for step in STEPS])
            group = [r for r in tests if r["h"] == h and r["target"] == tag]
            assert [r["fraction"] for r in group] == [-.65, -.4, 0, .4, .65]
            for row in group:
                passage(row)
                assert max(abs(a-row["low"]), abs(b-row["high"])) < 1e-14
                f = row["fraction"]
                assert abs(row["speed"]-(a+b)/2-f*(b-a)) < 1e-14
                assert row["error"] < 2e-9
                assert row["outcome"] == (tag if abs(f) < .5 else 0)
    print("33   Verified 7,383 aligned speeds and 40 predictions on two finer grids")


if __name__ == "__main__":
    check()
