"""Verify measured work and signed charge, translations and late concentration."""
import csv
from math import dist, isclose, isfinite
from pathlib import Path


HERE = Path(__file__).parent
BASE = (.75, 45, .25, 24, .8)
KEY = "h width dt inner gamma seed name outer mode"


def table(path, fields):
    output = {}
    with path.open() as file:
        for raw in csv.DictReader(file):
            r = {k: v if k in ("name", "mode") else float(v) for k, v in raw.items()}
            assert all(isfinite(v) for k, v in r.items() if k not in ("name", "mode"))
            key = tuple(r[k] for k in fields.split())
            assert key not in output
            output[key] = r
    return output


def check():
    starts = table(HERE/"starts.csv", KEY)
    data = table(HERE/"history.csv", KEY+" time")
    src = table(HERE.parent/"14-isolation"/"history.csv", "h width dt seed name outer mode time")
    cases = [(*BASE, i, 14, "coupled") for i in range(1, 9)]
    cases += [(*BASE, i, r, "coupled") for i in (1, 5) for r in (12, 16)]
    cases += [(*BASE, i, 14, "free") for i in (1, 5)]
    cases += [(*setup, 1, 14, "coupled") for setup in
              ((.75, 57, .25, 33, .8), (.75, 45, .25, 24, .4),
               (.75, 45, .125, 24, .8), (.5, 45, .2, 24, .8))]
    assert starts.keys() == {(*case[:6], name, *case[6:]) for case in cases
                             for name in ("small", "large")}
    expected = set()
    for key, a in starts.items():
        h, width, dt, inner, strength, seed, name, outer, mode = key
        first = data[*key, 40]
        q0, e0, half0 = a["q0"], a["e0"], a["half0"]
        ref = src[h, 45, dt, seed, name, outer, mode, 40]
        assert all(isclose(first[k], ref[k]) for k in ("q", "energy", "peak", "max12"))
        assert (first["q"], first["energy"], first["half"]) == (q0, e0, half0)
        main = key[:5] == BASE and outer == 14
        end = 440 if mode == "free" else 2040 if main and seed in (1, 5) else 1040
        last = first
        for t in range(40, end+1, 20):
            expected.add((*key, t))
            r = data[*key, t]
            assert 0 <= r["work"] and r["work"] >= last["work"]
            assert r["n_shift"]-last["n_shift"] in (0, 1)
            assert r["clearance"] > 16
            assert 0 < r["q8"] <= r["q12"] <= r["q16"] <= r["q"]+1e-8
            assert r["max12"] > 0 and 0 < r["rms12"] < 12
            assert 0 < r["peak"] and 0 < r["energy"]
            dq = r["q"]+r["q_sink"]+r["q_cut"]-q0
            dh = r["half"]+r["work"]+r["half_cut"]-r["defect"]-half0
            assert abs(dq-r["q_error"]) < q0*1e-11 and abs(dq) < q0*1e-9
            assert abs(dh-r["h_error"]) < e0*1e-11 and abs(dh) < e0*1e-9
            assert abs(r["q_cut"]) < q0*.0001 and abs(r["half_cut"]) < e0*.0001
            assert abs(r["defect"]) < e0*.002
            if mode == "free":
                assert r["defect"] == 0
            if mode == "coupled" and t >= 440:
                assert r["q12"]/q0 > .70 and r["max12"] > .5
            last = r
        if mode == "free":
            assert last["max12"] < .002
            assert data[*key[:-1], "coupled", 440]["max12"] > .59
        else:
            assert dist([first[k] for k in "xyz"], [last[k] for k in "xyz"]) > 100
            main_row = data[*BASE, seed, name, 14, mode, 1040]
            if outer == 14:
                assert abs(data[*key, 1040]["q12"]/main_row["q12"]-1) < .03
            if main:
                assert .76 < main_row["q12"]/q0 < .85
                assert .58 < main_row["max12"] < .70
    assert data.keys() == expected
    print("15   Verified 36 moving boxes, charge and energy budgets and late cores")


if __name__ == "__main__":
    check()
