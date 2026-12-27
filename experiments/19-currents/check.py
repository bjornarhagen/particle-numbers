"""Check paired launches and the concentration split in uneven 3D clouds."""
import csv
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).parent
BASE = (1., 60, .25, 40, .6)
KEY = "h width dt inner gamma q0 branch seed kick"


def table(path, fields):
    out = {}
    with path.open() as file:
        for raw in csv.DictReader(file):
            r = {k: v if k == "branch" else float(v) for k, v in raw.items()}
            assert all(isfinite(v) for k, v in r.items() if k != "branch")
            key = tuple(r[k] for k in fields.split())
            assert key not in out
            out[key] = r
    return out


def check():
    starts = table(HERE/"starts.csv", KEY)
    history = table(HERE/"history.csv", KEY+" time")
    pairs = [(*BASE, q, "diffuse", seed, .08) for q in (70, 80) for seed in (1, 5, 8)]
    pairs += [(*BASE, q, "compact", 1, .08) for q in (70, 80)]
    pairs += [(*BASE, 80, "diffuse", 1, .04)]
    pairs += [(*g, 80, "diffuse", 1, .08) for g in
              ((1., 72, .25, 52, .6), (1., 60, .125, 40, .6), (.75, 60, .25, 40, .6))]
    expected = {(*p[:-1], s*p[-1]) for p in pairs for s in (-1, 1)}
    expected.update((*BASE, q, "diffuse", 1, 0) for q in (70, 80))
    assert starts.keys() == expected
    assert history.keys() == {(*k, t) for k in expected for t in range(0, 1601, 20)}
    for k, start in starts.items():
        q, branch, seed, kick = k[5:]
        assert abs(start["q"]-q) < 1e-8
        first = history[*k, 0]
        assert (start["q"], start["e"], start["half"]) == (
            first["q"], first["energy"], first["half"])
        if kick > 0:
            other = (*k[:-1], -kick)
            for col in ("omega", "q", "e"):
                assert isclose(start[col], starts[other][col], rel_tol=1e-11)
            assert isclose(first["peak"], history[*other, 0]["peak"])
            assert abs(first["q12"]-history[*other, 0]["q12"]) < .005
            assert history[*k, 20]["q12"] > history[*other, 20]["q12"]+.2
        last_work = 0
        for t in range(0, 1601, 20):
            r = history[*k, t]
            assert last_work <= r["work"]
            last_work = r["work"]
            dq = r["q"]+r["q_sink"]-start["q"]
            dh = r["half"]+r["work"]-r["defect"]-start["half"]
            assert abs(dq-r["q_error"]) < 1e-9 and abs(dq) < q*1e-9
            assert abs(dh-r["h_error"]) < 1e-9 and abs(dh) < q*1e-9
            assert 0 < r["q12"] <= r["q30"] <= r["q"]+1e-8
            assert 0 < r["max12"] <= 1 and r["peak"] > 0
            assert max(abs(r[c]) for c in "xyz") < .1
            if branch == "compact":
                assert r["q12"] > .92*q
            elif t >= 1200:
                if kick < 0:
                    assert r["q12"] < .08*q and r["max12"] < .02
                else:
                    assert r["q12"] > .60*q and r["max12"] > .29
    print("19   Verified 12 paired 3D releases, two zero-kick controls and charge and energy balances")


if __name__ == "__main__":
    check()
