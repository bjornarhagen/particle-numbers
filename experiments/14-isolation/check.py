"""Verify the paired free and coupled copies and their concentration measures."""
import csv
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).parent
BASE = (.75, 45, .25)


def read(name, fields):
    table = {}
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            r = {k: v if k in ("name", "mode") else float(v) for k, v in row.items()}
            assert all(isfinite(v) for k, v in r.items() if k not in ("name", "mode"))
            key = tuple(r[k] for k in fields.split())
            assert key not in table
            table[key] = r
    return table


def check():
    keys = "h width dt seed name outer mode"
    starts = read("starts.csv", keys)
    data = read("history.csv", keys+" time")
    cases = [(*BASE, seed, 14) for seed in range(1, 9)]
    cases += [(*BASE, seed, r) for seed in (1, 5) for r in (12, 16)]
    cases += [(.75, 60, .25, 1, 14), (.75, 45, .125, 1, 14), (.5, 45, .2, 1, 14)]
    pairs = {(*c[:4], name, c[4]) for c in cases for name in ("small", "large")}
    assert starts.keys() == {(*key, mode) for key in pairs for mode in ("free", "coupled")}
    assert data.keys() == {(*key, t) for key in starts for t in (40, 60, 80, 100)}
    with (HERE.parent/"13-response"/"kicks.csv").open() as f:
        source = {(float(r["h"]), float(r["width"]), int(r["seed"])): r
                  for r in csv.DictReader(f) if r["target"] == "none"}
    for key in pairs:
        h, width, dt, seed, name, outer = key
        start = starts[*key, "coupled"]
        assert 0 < start["expected"] < 500
        for k in ("x", "y", "z", "expected"):
            assert start[k] == starts[*key, "free"][k]
        if dt != .125:
            ref = source[h, width, seed]
            assert all(start[axis] == float(ref[axis+name[0]]) for axis in "xyz")
            assert start["expected"] >= float(ref["q"+name[0]])
        for k in ("q", "peak", "volume", "max12", "max18"):
            assert data[*key, "free", 40][k] == data[*key, "coupled", 40][k]
        for mode in ("free", "coupled"):
            initial = data[*key, mode, 40]
            for t in (40, 60, 80, 100):
                r = data[*key, mode, t]
                assert isclose(r["q"], start["expected"]) and isclose(r["centered"], r["q"])
                assert isclose(r["energy"]/r["q"], r["e_over_q"])
                assert abs(r["energy"]/initial["energy"]-1) < .002
                assert 0 < r["max12"] <= r["max18"] <= 1.01
                assert 0 < r["volume"] < (2*width)**3 and r["peak"] > 0
                if mode == "free" or name == "small":
                    assert r["e_over_q"] > 1
                elif outer == 14:
                    assert r["e_over_q"] < 1
        last, free = (data[*key, m, 100] for m in ("coupled", "free"))
        assert last["max12"] > .48 and free["max12"] < .09
        assert last["max18"] > .69 and free["max18"] < .24
        assert free["volume"] > 12*last["volume"]
        if (h, width, dt) == BASE and outer == 14:
            assert last["max12"] > .50

    # A tighter cut reverses the energy test while barely changing concentration.
    cuts = [(*BASE, 5, "large", outer, "coupled") for outer in (12, 14)]
    tight, main = cuts
    assert data[*tight, 40]["e_over_q"] > 1 > data[*main, 40]["e_over_q"]
    assert abs(data[*tight, 100]["max12"]-data[*main, 100]["max12"]) < .01
    print("14   Verified 30 pairs, matched initial measurements, charge, energy and concentration")


if __name__ == "__main__":
    check()
