"""Verify charge balance, identity labels and the response to opposite kicks."""
import csv
from cmath import phase
from math import dist, isclose, isfinite, pi
from pathlib import Path

import exchange
import track


HERE = Path(__file__).parent
CASES = [(.75, 45, seed) for seed in range(1, 9)] + [(.75, 30, 1), (.75, 60, 1), (.5, 45, 1)]
NAMES = ("small", "large")
BRANCHES = [("none", 0)] + [(name, sign) for name in NAMES for sign in (-1, 1)]


def index(path, *fields):
    table = {}
    with path.open() as file:
        for row in csv.DictReader(file):
            r = {k: v if k in ("target", "name") else float(v) for k, v in row.items()}
            assert all(isfinite(v) for k, v in r.items() if k not in ("target", "name"))
            key = tuple(r[k] for k in ("h", "width", "seed", *fields))
            assert key not in table
            table[key] = r
    return table


def position(row, suffix=""):
    return tuple(row[axis+suffix] for axis in "xyz")


def check(folder=HERE):
    track.controls()
    exchange.controls()
    launches = index(folder/"kicks.csv", "target", "sign")
    balance = index(folder/"balance.csv", "time")
    tracks = index(folder/"tracks.csv", "target", "sign", "time", "name")
    assert launches.keys() == {(*c, *b) for c in CASES for b in BRANCHES}
    assert balance.keys() == {(*c, t) for c in CASES for t in range(40, 81 if c[1] == 30 else 101, 2)}
    assert tracks.keys() == {(*key[:3], *b, key[3], name)
                             for key in balance for b in BRANCHES for name in NAMES}

    for case in CASES:
        end = 80 if case[1] == 30 else 100
        base = launches[*case, "none", 0]
        assert 0 < base["qs"] < base["ql"] < 500
        assert dist(position(base, "s"), position(base, "l")) >= 16
        for target, sign in BRANCHES:
            launch = launches[*case, target, sign]
            assert all(launch[k] == base[k] for k in "xs ys zs xl yl zl qs ql".split())
            assert 0 <= launch["max_dq"] < 1e-12 and 0 <= launch["max_dp"] < 1e-12
            assert abs(launch["energy_end"]/launch["energy40"]-1) < .001
            assert (launch["angle"] > 0) == (sign != 0)
            if sign:
                assert launch["energy40"] > base["energy40"]

        initial = balance[*case, 40]
        assert initial["forward"] == initial["backward"] == 0
        previous = initial
        for t in range(40, end+1, 2):
            flow = balance[*case, t]
            assert all(flow[k] >= previous[k] for k in ("forward", "backward"))
            residual = flow["first"]-initial["first"]+flow["forward"]-flow["backward"]
            assert abs(flow["residual"]) < 1e-8 and abs(residual-flow["residual"]) < 1e-8
            previous = flow
            for target, sign in BRANCHES:
                pair = [tracks[*case, target, sign, t, name] for name in NAMES]
                separation = dist(*map(position, pair))
                assert separation >= 16
                for r in pair:
                    assert isclose(separation, r["separation"])
                    if t > 40:
                        last = tracks[*case, target, sign, t-2, r["name"]]
                        assert dist(position(last), position(r)) < 1.1
                    assert isclose(r["clearance"], case[1]-max(map(abs, position(r))))
                    assert r["clearance"] >= 8 and abs(r["total"]/500-1) < 1e-9
                    assert 0 < r["q6"] < r["q8"] < 500 and r["peak"] > 0
                    assert 0 < r["coherence"] <= 1
                    assert min(r["field_change"], r["power_change"]) >= 0
                    if not sign:
                        assert r["field_change"] == r["power_change"] == 0
                    if t == 40:
                        ref = tracks[*case, "none", 0, t, r["name"]]
                        assert all(isclose(r[k], ref[k], abs_tol=1e-10)
                                   for k in ("x", "y", "z", "q6", "q8", "peak", "z_charge"))
                        assert r["power_change"] < 1e-12
                        assert (r["field_change"] > 0) == (r["name"] == target)

        if end == 100:
            for target in NAMES:
                for name in NAMES:
                    plus, minus = (tracks[*case, target, s, end, name] for s in (1, -1))
                    dz = (plus["z"]-minus["z"])/2
                    dqz = (plus["z_charge"]-minus["z_charge"])/2
                    if name == target:
                        assert dz > 1.5 and dqz > .8
                    else:
                        assert abs(dz) < .25 and abs(dqz) < .15
        if case[:2] == (.75, 45):
            final = balance[*case, 100]
            assert abs(final["first"]-initial["first"])/500 < .011
            assert .035 < (final["forward"]+final["backward"])/500 < .058
            for name in NAMES:
                series = [tracks[*case, "none", 0, t, name] for t in range(40, 101, 2)]
                z = [complex(r["mean_re"], r["mean_im"]) for r in series]
                angles = [phase(b/a) for a, b in zip(z, z[1:])]
                assert min(map(abs, z)) > .18 and max(map(abs, angles)) < 2.1
                assert 8.4 < sum(angles)/(2*pi) < 9.02
                ratio = series[-1]["q8"]/series[0]["q8"]
                assert (.69 < ratio < .80 if name == "small" else .96 < ratio < 1.02)
                other = "large" if name == "small" else "small"
                def response(label):
                    plus, minus = (tracks[*case, name, s, 100, label] for s in (1, -1))
                    return (plus["z"]-minus["z"])/2
                assert abs(response(other)) < .06*response(name)

    # Experiment 11 used half-peak centroids before any local tracking.
    with (HERE.parent/"11-phase"/"history.csv").open() as file:
        ref, = (r for r in csv.DictReader(file) if r["kind"] == "offset" and
                tuple(float(r[k]) for k in ("h", "width", "seed", "time")) == (.75, 30, 1, 40))
    base = launches[.75, 30, 1, "none", 0]
    assert isclose(dist(position(base, "s"), position(base, "l")), float(ref["separation"]))
    assert isclose(base["qs"]/500, float(ref["small8"]))
    assert isclose(base["ql"]/500, float(ref["large8"]))
    print("13   Verified 55 branches, charge balance, paired responses and the original split")


if __name__ == "__main__":
    check()
