"""Measure nested collision windows relative to a nearby broad one."""
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import groupby
import os

import numpy as np

import windows


GRIDS = (windows.BASE, windows.FINE, (.03125, .00625, 160, 240, 8))


def outcome(row):
    return int(row[6]) if row[7] == 3 else 0


def offsets():
    return sorted({v for a, b, step in ((-620000, -480000, 200),
                                       (-595000, -567000, 40),
                                       (-592000, -576000, 10))
                   for v in range(a, b+1, step)})


def edges(pool, run, left, right, inside):
    """Bracket the two edges around a known interior speed."""
    tag = outcome(run(inside))
    assert tag > 0
    assert outcome(run(left)) != tag and outcome(run(right)) != tag
    lo, hi = inside, inside
    while max(lo-left, right-hi) > 1.e-10:
        a, b = (lo+left)/2, (hi+right)/2
        x, y = pool.map(run, (a, b))
        if outcome(x) == tag:
            lo = a
        else:
            left = a
        if outcome(y) == tag:
            hi = b
        else:
            right = b
    return left, lo, hi, right


def bands(rows):
    start = 0
    for tag, group in groupby(rows, key=outcome):
        part = list(group)
        count = len(part)
        if tag and start > 0 and start+count < len(rows):
            yield tag, start, start+count-1
        start += count


def forecast(pool, solver, observed):
    """Predict both edges on two finer grids before running the new speeds."""
    # Use the fourth-order time and sixth-order spatial errors as a model.
    h = np.array([grid[0] for grid in GRIDS])/GRIDS[0][0]
    basis = np.column_stack((np.ones_like(h), h**4, h**6))
    tests = []
    for size in (1/64, 1/128):
        x = size/GRIDS[0][0]
        for tag in range(4, 8):
            y = np.array([observed[grid[0], tag] for grid in GRIDS])
            lo, hi = np.array([1, x**4, x**6])@np.linalg.solve(basis, y)
            assert hi > lo
            for fraction in (-.65, -.40, 0., .40, .65):
                speed = (lo+hi)/2+fraction*(hi-lo)
                tests.append((size, size/5, tag, lo, hi, fraction, speed))

    def measure(test):
        size, dt, tag, lo, hi, fraction, speed = test
        row = windows.trial(solver, (size, dt, 160, 240, 8, speed))[0]
        return (*test, outcome(row), row[6], row[7], row[17], row[9])

    with (windows.HERE/"forecast.csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow("h dt target low high fraction speed outcome hits reached t6 error".split())
        for row in pool.map(measure, tests):
            writer.writerow(row)
            output.flush()
            print("forecast", row[:3], row[5:8], flush=True)


def main():
    solver = windows.compile_solver()
    steps = offsets()
    with (windows.HERE/"anchors.csv").open("w", newline="") as a, \
         (windows.HERE/"scan.csv").open("w", newline="") as b, \
         (windows.HERE/"bands.csv").open("w", newline="") as c:
        anchors, scan, results = [csv.writer(f, lineterminator="\n") for f in (a, b, c)]
        anchors.writerow("h dt outside_low low high outside_high midpoint".split())
        scan.writerow("h dt offset speed outcome hits reached hit1 hit2 hit3 hit4 hit5 t6 error".split())
        results.writerow("h dt outcome first last samples outside_low low high outside_high".split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            observed = {}
            for grid in GRIDS:
                def run(speed):
                    return windows.trial(solver, (*grid, speed))[0]
                left, lo, hi, right = edges(pool, run, .1882, .1889, .18855)
                base = .5*(lo+hi)
                anchors.writerow((*grid[:2], left, lo, hi, right, base))
                a.flush()
                print("3-hit anchor", grid[:2], base, flush=True)
                rows = []
                for i, row in enumerate(pool.map(run, [base+v*1.e-9 for v in steps])):
                    scan.writerow((*grid[:2], steps[i], row[5], outcome(row), *row[6:8],
                                   *row[10:15], row[17], row[9]))
                    rows.append(row)
                    if i % 500 == 0:
                        print(grid[:2], i, len(steps), flush=True)
                        b.flush()
                b.flush()
                # For each bounce count, resolve the widest contiguous sampled
                # interval that has at least two positive samples.
                best = {}
                for tag, start, end in bands(rows):
                    span = steps[end]-steps[start]
                    if end-start >= 1 and (tag not in best or span > best[tag][0]):
                        best[tag] = span, start, end
                for tag, (_, i, j) in sorted(best.items()):
                    limits = edges(pool, run, rows[i-1][5], rows[j+1][5], rows[(i+j)//2][5])
                    results.writerow((*grid[:2], tag, steps[i], steps[j], j-i+1, *limits))
                    observed[grid[0], tag] = limits[1:3]
                c.flush()
            forecast(pool, solver, observed)


if __name__ == "__main__":
    main()
