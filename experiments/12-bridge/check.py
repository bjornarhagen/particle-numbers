"""Check the saved path, cross-experiment controls and refined count changes."""
import csv
from math import isclose, isfinite, pi
from pathlib import Path


HERE = Path(__file__).parent


def rows(path):
    with path.open() as file:
        for row in csv.DictReader(file):
            yield {k: (v if k == "kind" else float(v) if v else None)
                   for k, v in row.items()}


def index(name, *fields):
    table = {}
    for r in rows(HERE/name):
        assert all(v is None or isfinite(v) for v in r.values())
        key = tuple(r[k] for k in ("h", "width", "seed", *fields))
        assert key not in table
        table[key] = r
    return table


def split(row):
    return min(row["n25"], row["n50"]) > 1


def check():
    starts = index("starts.csv", "s")
    history = index("history.csv", "s", "time")
    brackets = index("brackets.csv", "side", "depth")
    grids = [(.75, 30, seed) for seed in range(1, 9)] + [(.5, 30, 1), (.75, 39, 1)]
    regular = set()
    extra = {}
    expected = set()
    for grid in grids:
        n = 40 if grid in ((.75, 30, 1), (.75, 30, 5)) else 10
        regular.update((*grid, i/n) for i in range(-n, n+1))
        center = history[*grid, 0, 40]
        assert center["bridge"] < .19 < .77 < center["second"]
        example = history[*grid, .2, 40]
        assert (example["n25"], example["n50"]) == (1, 2)
        for side in (-1, 1):
            i = next(i for i in range(1, n+1) if not split(history[*grid, side*i/n, 40]))
            assert not any(split(history[*grid, side*j/n, 40]) for j in range(i, n+1))
            a, b = side*(i-1)/n, side*i/n
            for depth in range(7):
                key = (*grid, side, depth)
                expected.add(key)
                r = brackets[key]
                assert (r["split_s"], r["other_s"]) == (a, b)
                assert split(history[*grid, a, 40]) and not split(history[*grid, b, 40])
                assert 0 < r["tv"] <= 1 and 0 < r["max_difference"] <= 1
                if depth:
                    previous = brackets[*grid, side, depth-1]
                    assert 1.94 < previous["tv"]/r["tv"] < 2.07
                if depth == 6:
                    assert r["tv"] < .00162 and r["max_difference"] < .004
                    inner, outer = history[*grid, a, 40], history[*grid, b, 40]
                    assert inner["n25"] == inner["n50"] == 2
                    if side < 0:
                        assert outer["second"] < .50 <= inner["second"]
                        assert outer["n25"] == 2 and outer["n50"] == 1
                    else:
                        assert inner["bridge"] < .25 <= outer["bridge"]
                        assert outer["n25"] == 1 and outer["n50"] == 2
                if depth < 6:
                    mid = round((a+b)/2, 12)
                    extra[*grid, mid] = depth+1
                    if split(history[*grid, mid, 40]):
                        a = mid
                    else:
                        b = mid
    assert brackets.keys() == expected
    assert starts.keys() == regular | extra.keys()
    assert history.keys() == ({(*key, t) for key in regular for t in (32, 40, 48, 56)}
                              | {(*key, 40) for key in extra})
    for key, start in starts.items():
        assert start["depth"] == extra.get(key, 0)
        assert 0 < start["max_jump"] < pi/2 and start["beta"] > 0
        assert 0 <= start["error"] < 1e-11
        assert abs(start["e_over_q"]-starts[*key[:3], 0]["e_over_q"]) < 3e-11
    for r in history.values():
        assert abs(r["q_total"]/500-1) < 1e-9 and r["peak"] > 0
        assert (r["energy_change"] is not None) == (r["time"] == 40)
        if r["energy_change"] is not None:
            assert abs(r["energy_change"]) < .001
        assert 0 <= r["bridge"] == r["saddle"] <= r["second"] <= 1
        assert isclose(r["second"]-r["bridge"], r["prominence"], abs_tol=2e-12)
        assert r["distance"] >= 0
        for percent in (10, 25, 50, 75):
            count = r[f"n{percent}"]
            assert count >= 1 and count.is_integer()
            if r["bridge"] < percent/100 <= r["second"]:
                assert count >= 2

    # Compare all three original phase maps in all ten matched groups.
    repeated = 0
    for row in rows(HERE.parent/"11-phase"/"history.csv"):
        if row["time"] not in (32, 40, 48, 56):
            continue
        s = {"negative": -1, "offset": 0, "positive": 1}[row["kind"]]
        ref = history[row["h"], row["width"], row["seed"], s, row["time"]]
        assert isclose(ref["peak"], row["peak_power"], rel_tol=1e-8)
        assert (ref["n25"], ref["n50"]) == (row["pieces25"], row["pieces50"])
        repeated += 1
    assert repeated == 120
    print(f"12   Verified {len(starts)} matched releases, 120 repeated samples and 20 refinements")


if __name__ == "__main__":
    check()
