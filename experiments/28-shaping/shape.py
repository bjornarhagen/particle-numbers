"""Equal energy, different spatial phases. Run python run.py 28."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import sqrt
import os

import numpy as np

from cube import Cube, GRIDS, G, HERE
import release


KEY = "h width dt delta size sign shape"
SHAPES = ("standard", "quadratic", "optimal", "cancel", "uneven", "mixed")


def shapes(cube, minimum):
    """Equalize the quadratic costs at the fold before matching finite kicks."""
    w, (u, v), df, _ = minimum
    _, perp, inverse = cube.phase_inverse(minimum)

    def cost(pattern):
        a = pattern*v
        return cube.dot(a, -cube.lap(a)+(G*(u*u-1)+16*v*v+1-w*w)*a)

    f = cube.r2/(100+cube.r2)
    norm = cost(f)
    optimum = inverse/v
    g = optimum*sqrt(norm/cost(optimum))
    projection = cube.dot(perp, v*g)
    efficiency = (cube.dot(perp, v*f)/projection)**2
    residual = f-sqrt(efficiency)*g
    data = {}
    for name, a in zip(SHAPES, (f, cube.r2, g, residual)):
        phase = a*sqrt(norm/cost(a))
        overlap = cube.dot(perp, v*phase)/projection
        assert abs(cost(phase)/norm-1) < 1e-10
        data[name] = phase, overlap
    assert abs(data["cancel"][1]) < 1e-10
    return data


def expand(cube, shape):
    idx = abs(np.arange(1-cube.n, cube.n))
    return np.pad(shape[np.ix_(idx, idx, idx)], 1, mode="edge")


def increments(v, field, h):
    # The vacuum has zero v, so bonds touching it contribute no phase energy.
    bonds, angles = [], []
    for ax in range(3):
        a, p = np.moveaxis(v, ax, 0), np.moveaxis(field, ax, 0)
        bonds.append(h*(a[:-1]*a[1:]).ravel())
        angles.append(np.diff(p, axis=0).ravel())
    weight, angle = np.concatenate(bonds), np.concatenate(angles)

    def change(k):
        return 2*(weight@np.sin(.5*k*angle)**2)

    return change


def cases(cube, data, prepared):
    v, radial, angular, critical = (prepared[k] for k in (1, 3, 4, 6))
    reference = increments(v, radial, cube.h)
    for name in SHAPES:
        if name == "uneven":
            field, overlap = angular, 0.
        elif name == "mixed":
            field, overlap = (radial+angular)/sqrt(2), data["standard"][1]/sqrt(2)
        else:
            a, overlap = data[name]
            field = expand(cube, a)
        cost = increments(v, field, cube.h)
        sizes = [.85, 1.05]
        if name in ("quadratic", "optimal"):
            sizes += [.68, .74]
        for size in sizes:
            target = reference(size*critical)
            k = size*critical
            for _ in range(6):
                extra = cost(k)
                if abs(extra/target-1) < 1e-11:
                    break
                k *= sqrt(target/extra)
            assert abs(extra/target-1) < 1e-10
            ratio = overlap/data["standard"][1]*k/critical
            for sign in (-1, 1):
                yield size, sign, name, field, k, extra, overlap, ratio


def run(solver, grid, delta, prepared, case):
    size, sign, name, field, k, extra, overlap, ratio = case
    key = (*grid, delta, size, sign, name)
    result, track = release.trial(solver, grid, delta, prepared, sign*size, 0, phase=sign*k*field)
    n = len(release.KEY.split())
    return ((*key, k, extra, overlap, ratio, *result[n:]),
            [(*key, *row[n:]) for row in track])


def write(writer, row):
    writer.writerow(x if isinstance(x, str) or x is None else f"{x:.14g}" for x in row)


def main():
    solver = release.Solver()
    release.controls(solver)
    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"tracks.csv").open("w", newline="") as b, \
         (HERE/"phases.csv").open("w", newline="") as c:
        summary, tracks, phases = [csv.writer(file, lineterminator="\n") for file in (a, b, c)]
        summary.writerow((KEY+" amplitude extra overlap predicted "+release.FIELDS).split())
        tracks.writerow((KEY+" "+release.TRACK).split())
        phases.writerow("h width dt shape overlap radius phase power".split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for grid in GRIDS:
                cube = Cube(grid)
                minimum = cube.minimum()
                data = shapes(cube, minimum)
                for name, (phase, overlap) in data.items():
                    for i in range(cube.n):
                        write(phases, (*grid, name, overlap, i*cube.h,
                                       phase[i, 0, 0]-phase[0, 0, 0], minimum[1][1, i, 0, 0]**2))
                c.flush()
                for delta in ((.0625, .015625, .00390625) if grid == GRIDS[0] else (.015625,)):
                    prepared = release.prepare(cube, minimum, delta)
                    batch = cases(cube, data, prepared)
                    for row, samples in pool.map(lambda case: run(solver, grid, delta, prepared, case), batch):
                        write(summary, row)
                        for sample in samples:
                            write(tracks, sample)
                        a.flush()
                        b.flush()


if __name__ == "__main__":
    main()
