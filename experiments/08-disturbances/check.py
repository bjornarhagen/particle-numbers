"""Check the paired trials and the moving winding measurement."""
import csv
from collections import defaultdict
from math import hypot, isclose, isfinite
from pathlib import Path

from tracker import controls


def read(name):
    with (Path(__file__).parent/name).open() as file:
        for row in csv.DictReader(file):
            r = {k: float(v) if v != "" else None for k, v in row.items()}
            assert all(v is None or isfinite(v) for v in r.values())
            yield r


def split(rows):
    """First of three successive samples disconnected at both levels."""
    def divided(r):
        return r["pieces25"] > 1 and r["pieces50"] > 1
    return next((a["time"] for a, b, c in zip(rows, rows[1:], rows[2:])
                 if divided(a) and divided(b) and divided(c)), None)


def check():
    controls()
    starts = {}
    for r in read("starts.csv"):
        key = r["h"], r["width"], r["charge"]
        assert key not in starts
        starts[key] = r
        assert .7 < r["omega"] < r["e_over_q"] < 1
        assert 0 <= r["residual"] < 1e-7 and r["edge_v"] < .003 and r["rings"] == 0
    groups = defaultdict(list)
    for r in read("trials.csv"):
        key = tuple(r[k] for k in ("h", "width", "charge", "seed", "epsilon", "dt_over_h"))
        groups[key].append(r)
        assert abs(r["q_total"]/r["charge"]-1) < 1e-9
        assert isclose(hypot(r["nx"], r["ny"], r["nz"]), 1, abs_tol=1e-10)
        assert 0 <= r["gap"] <= 1 and 0 <= r["elongation"] <= 1
        assert r["pieces50"] >= 1 and r["pieces25"] >= 1
        assert (r["energy"] is not None) == (r["time"] % 60 == 0)
        assert (r["moving12"] is None) == (max(abs(r[k]) for k in "xyz")+12 > r["width"])
        for radius in ("4", "5", "6"):
            turn = r["turns"+radius]
            if turn is not None:
                assert r["min"+radius] >= .01 and r["gap"] >= .05 and turn.is_integer()
        assert r["phase_max"] > 0 and r["scale"] > 0

    expected = {(.5, 24, q, s, .05, .4) for q in range(300, 501, 25) for s in (1, 2, 3)}
    expected.update((h, w, q, 1, .05, .4) for q in (300, 400, 500)
                    for h, w in ((.375, 24), (.5, 32)))
    expected.update((.5, 24, q, 1, e, d) for q in (300, 500) for e, d in ((.025, .4), (.05, .2)))
    assert set(groups) == expected and set(starts) == {key[:3] for key in expected}
    for key, rows in groups.items():
        h, width, q, seed, eps, ratio = key
        end = 600 if 350 <= q <= 425 or key == (.5, 24, 500, 1, .05, .4) else 240
        assert [r["time"] for r in rows] == list(range(0, end+1, 3))
        initial = rows[0]
        assert all(initial["turns"+k] == 1 for k in "456")
        assert initial["pieces25"] == initial["pieces50"] == 1
        assert initial["energy"] < q
        assert max(abs(r["energy"]/initial["energy"]-1) for r in rows[::20]) < .001
        if q <= 375:
            assert split(rows) is not None
        if q >= 425:
            assert all(r["pieces25"] == r["pieces50"] == 1 for r in rows)
            assert all(r["turns"+k] == 1 for k in "456" for r in rows)
            assert min(r["moving12"] for r in rows) > .93

    for s in (1, 2, 3):
        paired = [groups[.5, 24, q, s, .05, .4] for q in range(300, 501, 25)]
        assert len({rows[0]["phase_max"] for rows in paired}) == 1
        assert all(split(rows) is None for rows in paired[5:])
    for q, times in ((300, [150, 177, 189]), (325, [171, 204, 216]),
                     (350, [204, 243, 255]), (375, [261, 321, 318]),
                     (400, [459, None, 558]), (425, [None]*3)):
        assert [split(groups[.5, 24, q, s, .05, .4]) for s in (1, 2, 3)] == times
    assert split(groups[.375, 24, 400, 1, .05, .4]) == 411
    assert split(groups[.5, 32, 400, 1, .05, .4]) == 462
    print("08   Verified moving probes, paired disturbances and extended runs")


if __name__ == "__main__":
    check()
