"""Independent 3D clocks for neighboring compact and diffuse states."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import acosh, ceil, exp, log, sqrt
import os

import numpy as np

from cube import Cube, GRIDS, HERE
import release


KEY = "h width dt delta epsilon"
START = "branch w shift q_target q_low q_high v_low v_high inner_low inner_high max_error"
TRACE = "branch time v_low v_high inner_low inner_high amplitude interior"
FIELDS = ("q_fold coefficient period twice_half period12 ten ten_e ten12 ten_e12 "
          "growth growth12 raw_ratio ratio ratio12")


def settings():
    which = os.environ.get("CLOCK_BATCH", "all")
    if which not in ("base", "closer", "all"):
        raise ValueError("Choose base, closer or all")
    for grid in GRIDS:
        if grid == GRIDS[0]:
            cases = [(4.**-j, .0004) for j in range(1, 10)]
            cases += [(4.**-j, .0002) for j in (2, 5, 8)]
        else:
            cases = [(4.**-j, .0004) for j in (2, 4, 6, 8)]
        if grid == GRIDS[3]:
            cases.append((4.**-9, .0004))
        if which != "closer":
            yield grid, cases
    if which != "base":
        yield GRIDS[0], [(4.**-j, .0004) for j in range(10, 13)]


def initial(solver, cube, minimum, delta, sign, epsilon):
    """Opposite displacements along the stationary family, each at the target charge."""
    h, width, dt = cube.grid
    w, state = cube.at_offset(minimum, delta, sign)
    goal = cube.charge(minimum[1], minimum[0])+delta
    tangent = cube.tangent(state, w)
    idx = abs(np.arange(1-cube.n, cube.n))
    shift = epsilon*sqrt(2*delta/minimum[-1])
    pair = []
    for dw in (-shift, shift):
        f = cube.solve(w+dw, state+dw*tangent)
        omega = goal/cube.dot(f[1], f[1])
        u, v = (a[np.ix_(idx, idx, idx)] for a in f)
        cur, old, _ = release.launch(solver, h, dt, np.pad(u, 1, constant_values=1),
                                     np.pad(v, 1), omega, 0.)
        pair.append((cur, old))
    return w, shift, goal, pair


def sample(solver, cube, minimum, delta, epsilon, sign):
    h, width, dt = cube.grid
    branch = "compact" if sign < 0 else "diffuse"
    key = (*cube.grid, delta, epsilon, branch)
    w, shift, goal, pair = initial(solver, cube, minimum, delta, sign, epsilon)
    stride = max(1, round(2/delta**.25/dt))
    steps = ceil((1300 if sign < 0 else 500)/(delta**.25*stride*dt))
    series = []
    drift = 0
    for j in range(steps+1):
        if j:
            pair = [solver.advance(*layers, h, dt, stride) for layers in pair]
        a, b = [solver.sample(*layers, h, dt) for layers in pair]
        drift = max(drift, abs(a[0]-goal), abs(b[0]-goal))
        if not j:
            ref = a-b
            start = (*key, w, shift, goal, a[0], b[0], a[2], b[2], a[1], b[1])
            assert ref[2] > 0 and ref[1] > 0
        series.append((*key, j*dt*stride, a[2], b[2], a[1], b[1],
                       (a[2]-b[2])/ref[2], (a[1]-b[1])/ref[1]))
    print(key, "charge error", f"{drift:.2g}", "final response", round(series[-1][-2], 4),
          flush=True)
    return (*start, drift), series


def times(series, col, levels=None, reverse=False):
    time = np.array([r[-7] for r in series])
    a = np.array([r[col] for r in series])
    if levels is None:
        if reverse:
            a = -a
        # Group rapid sign changes near each slow crossing. Accept a passage
        # only if it travels all the way from +0.3 to −0.3.
        armed, hits, group = False, [], []
        for j in range(1, len(a)):
            if a[j-1] >= .3:
                armed, group = True, []
            if armed and a[j-1] > 0 >= a[j]:
                group.append(time[j-1]+(time[j]-time[j-1])*a[j-1]/(a[j-1]-a[j]))
            if armed and a[j] < -.3:
                hits.append(np.mean(group))
                armed = False
        return hits
    hits = []
    for level in levels:
        i = np.flatnonzero(a >= level)[0]-1
        assert i >= 0 and a[i] > 0
        hits.append(time[i]+(time[i+1]-time[i])*log(level/a[i])/log(a[i+1]/a[i]))
    return hits


def summarize(key, q_fold, coefficient, compact, diffuse):
    t, t12 = [times(compact, col) for col in (-2, -1)]
    period, period12 = t[1]-t[0], t12[1]-t12[0]
    twice_half = 2*(times(compact, -2, reverse=True)[0]-t[0])
    levels = (10, 10*exp(1))
    u, v = [times(diffuse, col, levels) for col in (-2, -1)]
    span = acosh(levels[1])-acosh(levels[0])
    growth, growth12 = span/(u[1]-u[0]), span/(v[1]-v[0])
    return (*key, q_fold, coefficient, period, twice_half, period12, *u, *v, growth,
            growth12, period/(u[1]-u[0]), period*growth, period12*growth12)


def measure(solver, cube, minimum, coefficient, case):
    delta, epsilon = case
    (cs, compact), (ds, diffuse) = [sample(solver, cube, minimum, delta, epsilon, s)
                                   for s in (-1, 1)]
    row = summarize((*cube.grid, delta, epsilon), cube.charge(minimum[1], minimum[0]),
                    coefficient, compact, diffuse)
    return row, (cs, ds), compact+diffuse


def main():
    solver = release.Solver()
    release.controls(solver)
    with (HERE/"times.csv").open("w", newline="") as a, \
         (HERE/"starts.csv").open("w", newline="") as b, \
         (HERE/"series.csv").open("w", newline="") as c:
        writers = [csv.writer(file, lineterminator="\n") for file in (a, b, c)]
        for writer, labels in zip(writers, (FIELDS, START, TRACE)):
            writer.writerow((KEY+" "+labels).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for grid, cases in settings():
                cube = Cube(grid)
                minimum = cube.minimum()
                coefficient = cube.coefficients(minimum)[3]
                for row, starts, points in pool.map(
                        lambda case: measure(solver, cube, minimum, coefficient, case), cases):
                    for writer, file, batch in zip(writers, (a, b, c), ([row], starts, points)):
                        for record in batch:
                            writer.writerow(x if isinstance(x, str) else f"{x:.16g}" for x in record)
                        file.flush()


if __name__ == "__main__":
    main()
