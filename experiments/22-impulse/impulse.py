"""Predict the phase gradient needed to expand a compact sphere at fixed Q."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import ceil, pi, sqrt
import os

import numpy as np

import barrier
import fold
import profiles as p
import radial


KEY = "h width dt damping delta multiple"
FIELDS = ("q_fold q_start energy projection critical kick scale rate stride "
          "min_y max_y enter_time center_exit charge_exit exit_time last_time "
          "max_q_error removed left_time left_y right_y refined_time")
MULTIPLES = (.8, .95, .99, 1., 1.01, 1.05, 1.2)


def projection(r, f, w, dt, inertia):
    """Slow frequency velocity per radian of the spatial phase function."""
    rhs = np.zeros_like(f)
    rhs[1] = 2*w*f[1]
    b = r*p.linear(r, f, w, rhs)[1]
    phi = r*f[1]
    orth = b-phi*((b@phi)/(phi@phi))
    omega = w*fold.factor(w, dt)
    assert abs(orth@phi) < 1e-9
    shape = r*r/(100+r*r)
    return -2*omega*4*pi*r[0]*(orth@(phi*shape))/inertia


def prepare(grid, delta, stationary):
    h, width, dt, damping = grid
    r, f, w, q, curvature = stationary
    _, inertia, scale, rate = fold.constants(r, f, w, dt, curvature)
    scale *= sqrt(delta)
    rate *= delta**.25
    coefficient = projection(r, f, w, dt, inertia)
    assert coefficient < 0
    critical = (2/sqrt(3))*sqrt(2*delta/curvature)*rate/abs(coefficient)
    t, profile = barrier.compact(stationary, dt, delta)
    state = (*p.complete(r, profile, t), t*fold.factor(t, dt))
    gamma = damping*(np.maximum(state[0]/width-.75, 0)*4)**2
    center = p.center(f)[1]
    q12 = barrier.inner_charge(r, f, w, dt)
    eps = 1e-6
    a, b = [barrier.inner_charge(r, p.solve(r, s, f), s, dt) for s in (w-eps, w+eps)]
    qscale = (a-b)/(2*eps)*sqrt(2*delta/curvature)
    return state, gamma, center, q12, qscale, q, coefficient, critical, scale, rate


def drop(cur, h, center, scale):
    value = np.linalg.norm((4*cur[1:, 1]-.5*cur[1:, 2])/(3*h))
    return value, (center-value)/scale


def crossing(step, pair, h, dt, gamma, center, scale, start, steps, status):
    """Replay just the final sampling interval one step at a time."""
    cur, prev = pair
    removed = np.zeros(1)
    level = 2. if status == 1 else -.75
    left = drop(cur, h, center, scale)[1]
    for j in range(steps):
        cur, prev = radial.evolve(step, cur, prev, h, dt, 1, gamma, removed)
        right = drop(cur, h, center, scale)[1]
        if status*(right-level) > 0:
            assert status*(left-level) <= 0
            t = start+j*dt
            return t, left, right, t+dt*(level-left)/(right-left)
        left = right
    raise ArithmeticError("The replay missed the sampled crossing")


def trial(step, grid, delta, multiple, prepared):
    h, width, dt, damping = grid
    state, gamma, center, q12, qscale, q, coefficient, critical, scale, rate = prepared
    kick = multiple*critical
    key = (*grid, delta, multiple)
    cur, prev, energy = radial.start(state, dt, kick)
    stride = max(1, round(.01/rate))
    steps = round(stride/dt)
    assert abs(steps*dt-stride) < 1e-12
    removed = np.zeros(1)
    largest = 0.
    low, high = np.inf, -np.inf
    exits, entered = [0, 0], [False, False]
    entry = when = None
    refined = (None,)*4
    rows = []
    for j in range(ceil(25/(rate*stride))+1):
        time = j*stride
        if j:
            if entered[0] and not exits[0]:
                previous = cur.copy(), prev.copy()
            cur, prev = radial.evolve(step, cur, prev, h, dt, steps, gamma, removed)
        density = (4*pi*h/dt)*(prev[1]*cur[2]-prev[2]*cur[1])
        total = density.sum()
        if not j:
            start = total
        loss = removed[0]*(4*pi*h)
        largest = max(largest, abs(total+loss-(q+delta)))
        i = round(12/h)
        inside = density[:i].sum()+density[i]/2
        value, y = drop(cur, h, center, scale)
        z = (q12-inside)/qscale
        low, high = min(low, y), max(high, y)
        event = False
        for k, x in enumerate((y, z)):
            if not entered[k] and x >= -.35:
                entered[k] = event = True
            if entered[k] and not exits[k] and (x > 2 or x < -.75):
                exits[k] = 1 if x > 2 else -1
                event = True
        if entered[0] and entry is None:
            entry = time
        if exits[0] and when is None:
            when = time
            assert entry < when
            refined = crossing(step, previous, h, dt, gamma, center, scale,
                               time-stride, steps, exits[0])
        if event or j % 10 == 0:
            rows.append((*key, time, time*rate, value, inside, y, z))
        if all(exits):
            break
    print(f"{grid} delta={delta:.3g} k/k*={multiple:+.2f} exits={exits} "
          f"tau={time*rate:.3f}", flush=True)
    return (*key, q, start, energy, coefficient, critical, kick, scale, rate, stride,
            low, high, entry, *exits, when, time, largest, loss, *refined), rows


def cases():
    for grid in fold.GRIDS:
        stationary = fold.minimum(*grid[:3])
        for delta in fold.DELTAS[2:] if grid == fold.GRIDS[0] else fold.DELTAS[-1:]:
            prepared = prepare(grid, delta, stationary)
            for a in MULTIPLES:
                for sign in (-1, 1):
                    yield grid, delta, sign*a, prepared


def main():
    step = radial.compile_radial()
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"tracks.csv").open("w", newline="") as b:
        summary, tracks = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        summary.writerow((KEY+" "+FIELDS).split())
        tracks.writerow((KEY+" time tau center q12 y z").split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, samples in pool.map(lambda args: trial(step, *args), cases()):
                summary.writerow([None if x is None else f"{x:.15g}" for x in row])
                for sample in samples:
                    tracks.writerow([f"{x:.13g}" for x in sample])
                a.flush()
                b.flush()


if __name__ == "__main__":
    main()
