"""Compare long and short runs at identical speeds, including absent events."""
import csv
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    runs = {}
    with path.open() as file:
        for row in csv.DictReader(file):
            r = {k: float(v) for k, v in row.items()}
            assert all(isfinite(v) for v in r.values())
            if r["half_gap"] == 8:
                key = r["h"], r["target"], r["fraction"]
                assert key not in runs
                runs[key] = r
    return runs


def check():
    short = read(HERE.parent/"47-escape"/"results.csv")
    long = read(HERE/"extended.csv")
    assert len(long) == 45 and short.keys() == long.keys()
    for key, r in long.items():
        prev = short[key]
        assert r["width"] == 448 and r["duration"] == 800
        assert 2*r["width"]-r["half_gap"]-12 > r["duration"]
        assert 0 <= r["error"] < 1e-10 and r["hits800"].is_integer()
        assert r["hits800"] >= prev["hits420"]
        for name in ("dt", "low", "high", "speed", "energy", "hits240", "outcome240"):
            assert r[name] == prev[name]
        # Censor the new record at 420 before comparing it with experiment 47.
        for name in ("t4", "t5", "t6", "t12", "late_t6", "late_t12", "return_time"):
            event = r["t6"] if name in ("t4", "t5") else r[name]
            assert abs(prev[name]-(r[name] if event <= 420 else 0)) < 1e-6
        for name in ("count6", "late_count6", "passages"):
            assert r[name] == prev[name]
        assert r["return_time"] == 0
        assert r["passages"] == r["extensions"] == bool(r["t6"]) == bool(r["t12"])
        if r["t6"]:
            assert 0 < r["t4"] < r["t5"] < r["t6"] < r["t12"] <= 800
            assert r["count6"] == r["hits800"]
            # Extrapolate the last unit of travel through six more units.
            assert abs(r["t12"]-r["t6"]-6*(r["t6"]-r["t5"])) < 4
        assert r["late_t12"] == (r["t12"] if r["t6"] > 240 else 0)

    main = [r for r in long.values() if r["h"] == 1/32]
    inside = [r for r in main if abs(r["fraction"]) < .5]
    outside = [r for r in main if abs(r["fraction"]) > .5 and r["t12"]]
    assert len(inside) == 20 and all(r["count6"] == r["target"] for r in inside)
    assert sum(430 < r["t12"] < 452 for r in inside) == 6
    assert len(outside) == 7 and all(477 < r["t12"] < 637 for r in outside)
    assert sum(r["count6"] == r["target"] for r in outside) == 6
    for (h, n, f), r in long.items():
        if h == 1/48:
            assert abs(r["t12"]-long[1/32, n, f]["t12"]) < .1

    def counts(detector, stop):
        return tuple(sum(0 < r[detector] <= stop for r in group) for group in (inside, outside))

    assert [counts("t6", t) for t in (240, 250, 275, 420, 800)] == [
        (20, 0), (20, 2), (20, 6), (20, 7), (20, 7)]
    assert [counts("t12", t) for t in (240, 420, 460, 480, 575, 800)] == [
        (3, 0), (14, 0), (20, 0), (20, 2), (20, 6), (20, 7)]
    print("49   Verified 45 longer runs, shared events through 420 and delayed separation")


if __name__ == "__main__":
    check()
