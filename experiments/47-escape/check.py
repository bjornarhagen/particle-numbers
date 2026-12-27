"""Verify the integrator orders, frozen forecasts and detector comparisons."""
from collections import defaultdict
import csv
from itertools import product
from math import factorial, isfinite, pi, sqrt
from pathlib import Path

import numpy as np

import escape


HERE = Path(__file__).resolve().parent
FRACTIONS = (0., -.4, .4, -.48, .48, -.52, .52, -.65, .65)


def orders():
    # The constant term cancels by taking differences. Odd moments vanish
    # by reflection. Only the second moment survives through degree nine.
    weights = escape.STENCIL.astype(int)
    assert np.array_equal(weights, escape.STENCIL)
    assert [weights@np.arange(1, 5)**j for j in (2, 4, 6, 8)] == [5040, 0, 0, 0]
    # Expand the split flows as noncommuting words in drift A and kick B.
    # In exp(t(A+B)) every word of length m has coefficient 1/m!.
    assert np.array_equal(escape.STAGES, escape.STAGES[::-1])
    terms = {"": 1.}
    for s in escape.STAGES:
        for operator, factor in (("A", s/2), ("B", s), ("A", s/2)):
            nxt = defaultdict(float)
            for word, value in terms.items():
                for j in range(7-len(word)):
                    nxt[word+operator*j] += value*factor**j/factorial(j)
            terms = nxt
    for m in range(7):
        for letters in product("AB", repeat=m):
            assert abs(terms["".join(letters)]-1/factorial(m)) < 1e-14

    # Sample stability of the linearized vacuum modes on both grids.
    phase = np.linspace(0., pi, 513)
    for h in (1/32, 1/48):
        symbol = 2*weights@(1-np.cos(np.outer(np.arange(1, 5), phase)))/5040
        x = np.sqrt(4*h*h+symbol)/5
        a, b = np.ones_like(x), np.zeros_like(x)
        c, d = np.zeros_like(x), np.ones_like(x)
        for s in escape.STAGES:
            z = x*s
            a, b = a+z*c/2, b+z*d/2
            c, d = c-z*a, d-z*b
            a, b = a+z*c/2, b+z*d/2
        assert np.max(abs(a*d-b*c-1)) < 1e-13 and np.max(abs(a+d)) < 2


def intercepts():
    path = HERE/"bands.csv"
    if not path.exists():
        path = HERE.parent/"33-zoom"/"bands.csv"
    with path.open() as file:
        bands = {(float(r["h"]), int(r["outcome"])): np.array([float(r["low"]), float(r["high"])])
                 for r in csv.DictReader(file)}
    # These weights keep the constant and cancel h^4 and h^6.
    return {n: sum(c*bands[h, n] for c, h in zip((1, -80, 1024), (1/8, 1/16, 1/32)))/945
            for n in range(4, 8)}


def check_row(r, edges):
    h, n, f = r["h"], r["target"], r["fraction"]
    low, high = edges[n]
    assert abs(low-r["low"]) < 1e-15 and abs(high-r["high"]) < 1e-15
    assert abs((low+high)/2+f*(high-low)-r["speed"]) < 1e-15
    assert r["dt"] == h/5 and r["width"] == 256 and r["duration"] == 420
    assert abs(3*r["energy"]*sqrt(1-r["speed"]**2)/8-1) < 1e-10
    assert 0 <= r["error"] < 1e-10
    for field in ("hits240", "hits420", "count6", "late_count6", "passages", "extensions"):
        assert r[field].is_integer()
    assert 0 < r["hits240"] <= r["hits420"]
    assert r["outcome240"] == (r["count6"] if r["t6"] <= 240 else 0)
    assert r["outcome240"] == (n if abs(f) < .5 else 0)
    # In these runs no first passage was followed by another meeting.
    assert r["return_time"] == 0
    assert r["passages"] == bool(r["t6"]) and r["extensions"] == bool(r["t12"])
    if r["t6"]:
        assert 0 < r["t4"] < r["t5"] < r["t6"] <= 420
        assert r["count6"] == r["hits420"]
        if r["t6"] <= 240:
            assert r["hits240"] == r["count6"]
    else:
        assert r["t4"] == r["t5"] == r["t12"] == r["count6"] == 0
    if r["t6"] > 240:
        assert (r["late_count6"], r["late_t6"], r["late_t12"]) == (r["count6"], r["t6"], r["t12"])
    else:
        assert r["late_count6"] == r["late_t6"] == r["late_t12"] == 0
    if r["t12"]:
        assert r["t6"] < r["t12"] <= 420
        assert abs(r["t12"]-r["t6"]-6*(r["t6"]-r["t5"])) < 1.1
    assert bool(r["t12"]) == (abs(f) <= .4 or (n == 4 and abs(f) == .48))
    if abs(f) == .52 and n > 4:
        assert r["late_count6"] == n
    elif n == 4 and f == -.52:
        assert r["late_count6"] == 5
    else:
        assert r["late_count6"] == 0


def check():
    orders()
    edges = intercepts()
    runs = {}
    with (HERE/"results.csv").open() as file:
        for raw in csv.DictReader(file):
            r = {k: float(v) for k, v in raw.items()}
            assert all(isfinite(x) for x in r.values())
            key = (r["h"], r["half_gap"], r["target"], r["fraction"])
            assert key not in runs
            runs[key] = r
            check_row(r, edges)
    expected = {(1/32, 8, n, f) for n in edges for f in FRACTIONS}
    expected.update((1/32, 10, n, 0) for n in edges)
    expected.update((1/48, 8, 7, f) for f in FRACTIONS)
    assert runs.keys() == expected
    for n in edges:
        a, b = (runs[1/32, gap, n, 0] for gap in (8, 10))
        assert abs(b["t6"]-a["t6"]-2/a["speed"]) < 1e-5
    for f in FRACTIONS:
        a, b = (runs[h, 8, 7, f] for h in (1/32, 1/48))
        assert max(abs(a[k]-b[k]) for k in ("t6", "t12")) < .021
    assert [runs[h, 8, 7, .65]["hits420"] for h in (1/32, 1/48)] == [11, 12]
    print("47   Verified split and stencil orders, 49 collision predictions and late crossings")


if __name__ == "__main__":
    check()
