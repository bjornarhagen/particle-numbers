"""Check the 3D matched-energy comparisons including power, charge and damping."""
from collections import defaultdict
import csv
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRIDS = ((1, 64, .4, 48), (1, 80, .4, 64), (.75, 63, .3, 48))
PATTERNS = ("uneven_standard", "uneven_quadratic", "standard", "quadratic")


def read(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            r = {k: float(x) for k, x in row.items() if k != "pattern"}
            assert all(isfinite(x) for x in r.values())
            yield (*(r[k] for k in "h width dt inner sign".split()), row["pattern"]), r


def check():
    trials, traces = {}, defaultdict(list)
    for k, row in read("trials.csv"):
        assert k not in trials
        trials[k] = row
    for k, row in read("history.csv"):
        traces[k].append(row)
    expected = {(*g, 0, "still") for g in GRIDS}
    expected.update((*g, s, p) for g in GRIDS for s in (-1, 1)
                    for p in (PATTERNS if g == GRIDS[0] else PATTERNS[:2]))
    assert trials.keys() == traces.keys() == expected
    for key, launch in trials.items():
        grid, sign, pattern = key[:4], *key[4:]
        still = trials[*grid, 0, "still"]
        ref = trials[*grid, -1, "uneven_standard"]
        q = launch["q0"]
        assert launch["delta"] == .25 and abs(q-still["q_fold"]-.25) < 1e-9
        assert abs(launch["energy"]-launch["extra"]-still["energy"]) < 1e-10
        assert launch["critical"] == still["critical"]
        if sign:
            assert isclose(launch["extra"], ref["extra"], rel_tol=1e-9)
            assert sign*launch["k"] > 0 and launch["k"] == -trials[*grid, -sign, pattern]["k"]
            if pattern == "standard":
                assert isclose(abs(launch["k"]), .85*launch["critical"])
        else:
            assert not launch["k"] and not launch["extra"]
        seq = traces[key]
        assert [r["time"] for r in seq] == list(range(0, 6001, 30))
        start, finish = seq[0], seq[-1]
        assert q == start["q"] and not start["loss"]
        assert start["peak"] == traces[*grid, 0, "still"][0]["peak"]
        for row in seq:
            assert abs(row["q"]+row["loss"]-q) < 1e-9
            assert abs(row["q"]+row["loss"]-launch["q_fold"]-.25-row["error"]) < 3e-11
            assert abs(row["error"]) < 4e-10 and row["drift"] < .003
            assert 0 <= row["center"]**2 <= row["peak"]+1e-12
        odd = max(r["odd"] for r in seq)
        if pattern.startswith("uneven"):
            assert .00029 < odd < .00047
        else:
            assert odd < 1e-10
        if pattern.endswith("quadratic"):
            # Pair the first central dilution with the standard launch at the
            # same instant. Compare charge before substantial net absorption.
            other = traces[*grid, sign, pattern.replace("quadratic", "standard")]
            assert abs(other[0]["q12"]-start["q12"]) < .000026*q
            index = next(i for i, r in enumerate(seq) if r["q12"] < .5*q)
            assert 780 <= seq[index]["time"] <= 1200
            assert max(abs(r["loss"]) for r in seq[:index+1]) < .00013*q
            assert .891 < other[index]["q12"]/q < .901
            first = next(r["time"] for r in seq if r["q30"] < .1*q)
            assert 1530 <= first <= 2010
            assert .012 < finish["q30"]/q < .087 and finish["q"] > finish["q30"]
            assert .72 < finish["loss"]/q < .83
            assert finish["peak"]/start["peak"] < .0015
            assert max(r["peak"]/start["peak"] for r in seq if r["time"] >= 4500) < .007
            rebound = max((r for r in seq if r["time"] > first), key=lambda r: r["q30"])
            assert .296 < rebound["q30"]/q < .389
            assert .781 < rebound["q30"]/rebound["q"] < .846
            assert rebound["peak"]/start["peak"] < .016
        else:
            assert all(r["q30"] > .998*q for r in seq)
            assert 0 < finish["loss"] < (.018 if sign else .002)
    print("34   Verified 19 absorbing cube runs, equal energies, charge balance and peak dilution")


if __name__ == "__main__":
    check()
