"""Long radial comparison at matched phase energy, with a distant absorber."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import pi, sqrt
import os

import numpy as np

import barrier
import fold
import profiles as p
import radial


KEY = "h width dt delta size sign shape"
FIELDS = ("q_fold q_start energy extra kick critical scale rate exit exit_time half_time "
          "spread_time late_min12 late_max12 late_min30 late_max30 max_error last_sink")
COLUMNS = "time q sink center q12 q30 q90 y"
BASE = (.25, 320, .1)
GRIDS = (BASE, (.25, 448, .1), (.125, 320, .05))
DELTAS = (.25, .0625, .015625, .00390625)
END = 80000


def patterns(state, dt):
    r, f, w, q, curvature = state
    _, inertia, scale, rate = fold.constants(r, f, w, dt, curvature)
    phi = r*f[1]
    rhs = np.zeros_like(f)
    rhs[1] = 2*w*f[1]
    b = r*p.linear(r, f, w, rhs)[1]
    perp = b-phi*((phi@b)/(phi@phi))
    standard = r*r/(100+r*r)
    omega = w*fold.factor(w, dt)
    velocity = -2*omega*4*pi*r[0]*(perp@(phi*standard))/inertia
    critical = sqrt(8/(3*curvature))*rate/abs(velocity)
    # L(phi*g) = perp. Summing from the tail gives the successive differences of g.
    tail = np.cumsum((perp*phi)[::-1])[::-1]
    increments = r[0]**2*tail[1:]/(phi[1:]*phi[:-1])
    g = np.r_[0., np.cumsum(increments)]
    cancel = standard-g*((perp@(phi*standard))/(perp@(phi*g)))
    data = {"standard": standard, "quadratic": r*r, "optimal": g, "cancel": cancel}
    return {k: np.pad(x, 1, mode="edge") for k, x in data.items()}, scale, rate, critical


def cases():
    for grid in GRIDS:
        h, width, dt = grid
        state = fold.minimum(h, width, dt)
        r, f, w, q, _ = state
        patterns0, scale, rate, C = patterns(state, dt)
        center = p.center(f)[1]
        for d in DELTAS if grid == BASE else (.0625, .015625):
            t, profile = barrier.compact(state, dt, d)
            launch = (*p.complete(r, profile, t), t*fold.factor(t, dt))
            phi = launch[0]*launch[2]
            weights = 8*pi/h*phi[:-1]*phi[1:]

            def cost(pattern, k):
                return weights@np.sin(.5*k*np.diff(pattern))**2

            critical = C*d**.75
            info = (launch, q, center, scale*sqrt(d), rate*d**.25, critical)
            yield (*grid, d, 0., 0, "standard"), info, patterns0["standard"], 0., 0.
            for size in (.85, 1.05):
                goal = cost(patterns0["standard"], size*critical)
                for name, pattern in patterns0.items():
                    k = size*critical
                    for _ in range(8):
                        extra = cost(pattern, k)
                        if abs(extra/goal-1) < 1e-12:
                            break
                        k *= sqrt(goal/extra)
                    assert abs(extra/goal-1) < 1e-10
                    for sign in (-1, 1):
                        yield (*grid, d, size, sign, name), info, pattern, sign*k, extra


def trial(step, key, info, pattern, k, extra):
    h, width, dt, delta, size, sign, name = key
    state, q, center, scale, rate, critical = info
    cur, prev, energy = radial.start(state, dt, k, pattern=pattern)
    gamma = .6*(4*np.maximum(state[0]/width-.75, 0))**2
    removed = np.zeros(1)
    stride = 5
    steps = round(stride/dt)
    assert abs(steps*dt-stride) < 1e-10
    mask12, mask30, mask90 = [round(s/h) for s in (12, 30, 90)]
    status = 0
    entered = False
    when = half = spread = None
    largest = 0.
    rows, late = [], []
    for time in range(0, END+1, stride):
        if time:
            cur, prev = radial.evolve(step, cur, prev, h, dt, steps, gamma, removed)
        density = 4*pi*h/dt*(prev[1]*cur[2]-prev[2]*cur[1])
        total = density.sum()
        loss = 4*pi*h*removed[0]
        largest = max(largest, abs(total+loss-(q+delta)))
        if not time:
            start = total
        value = np.linalg.norm((4*cur[1:, 1]-.5*cur[1:, 2])/(3*h))
        y = (center-value)/scale
        q12 = density[:mask12].sum()+.5*density[mask12]
        q30 = density[:mask30].sum()+.5*density[mask30]
        if y >= -.35:
            entered = True
        if entered and not status and (y > 2 or y < -.75):
            status = 1 if y > 2 else -1
            when = time
        if half is None and value < center/2:
            half = time
        if spread is None and q30 < .1*start:
            spread = time
        if time >= 3*END/4:
            late.append((q12, q30))
        if time % 500 == 0 or (time <= 4000 and time % 50 == 0) or time in (when, half, spread):
            q90 = density[:mask90].sum()+.5*density[mask90]
            rows.append((*key, time, total, loss, value, q12, q30, q90, y))
    a, b = np.array(late).T
    print(key, "first", status, "spread", spread, "late Q30", round(b.min(), 4),
          round(b.max(), 4), flush=True)
    return (*key, q, start, energy, extra, k, critical, scale, rate, status, when, half, spread,
            a.min(), a.max(), b.min(), b.max(), largest, loss), rows


def main():
    step = radial.compile_radial()
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"history.csv").open("w", newline="") as b:
        writers = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        for writer, fields in zip(writers, (FIELDS, COLUMNS)):
            writer.writerow((KEY+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, samples in pool.map(lambda args: trial(step, *args), cases()):
                for writer, file, data in zip(writers, (a, b), ([row], samples)):
                    for r in data:
                        writer.writerow(x if isinstance(x, str) or x is None else f"{x:.14g}" for x in r)
                    file.flush()


if __name__ == "__main__":
    main()
