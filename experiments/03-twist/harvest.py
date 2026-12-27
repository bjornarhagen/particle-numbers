"""Extract one snapshot of closed contours, without following any loop twice."""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "02-box"))
from study import FIRST, Box, build, circles, components


def harvest():
    build()
    rows = []
    for seed in range(FIRST, FIRST + 32):
        u = Box(seed, 64, 1.).at(4)
        loops = [c for c in components(u) if c["interior"]]
        passes = circles(u, [c["path"] for c in loops])
        for i, (loop, ok) in enumerate(zip(loops, passes)):
            if ok:
                rows.append([len(rows) + 1, seed, i, round(loop["length"], 10)])
    with open(HERE / "lengths.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["id", "box_seed", "interior_index", "length"])
        w.writerows(rows)
    print(f"Extracted {len(rows)} lengths")


if __name__ == "__main__":
    harvest()
