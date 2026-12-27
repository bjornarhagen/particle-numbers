"""When does a compact sphere recoil past its diffuse partner?"""
import csv
from math import ceil, pi, sqrt

import numpy as np

import fold
import profiles as p
import radial


KEY = "h width dt damping delta ratio"
SUMMARY = ("q_fold q_prepared q_launch scale rate y0 y_peak center_exit charge_exit "
           "entry_time exit_time half_time last_time min_q12 max_q_error removed")
BASE = fold.GRIDS[0]
DELTAS = fold.DELTAS[1:]


def grids():
    yield BASE, DELTAS
    for grid in fold.GRIDS[1:]:
        yield grid, (DELTAS[1], DELTAS[-1])


def compact(stationary, dt, excess):
    """Continue from the fold to a higher charge on its compact branch."""
    r, f, w, q, _ = stationary

    def error(r, a, t):
        return p.charge(r, a, t)*fold.factor(t, dt)-q-excess

    side = w-.004*sqrt(excess)
    outer = p.solve(r, side, f)
    assert error(r, outer, side) > 0
    t, a = p.root(r, (w, f), (side, outer), error)
    a = fold.polish(r, a, t)
    for _ in range(2):
        t -= error(r, a, t)/fold.slope(r, a, t, dt)
        a = fold.polish(r, a, t)
    assert t < w and abs(error(r, a, t)) < 1e-10
    return t, a


def inner_charge(r, f, w, dt):
    q = 4*pi*r[0]*w*fold.factor(w, dt)*(r*f[1])**2
    i = round(12/r[0])-1
    return q[:i].sum()+q[i]/2


def experiment(step, grid, stationary, delta):
    h, width, dt, damping = grid
    r, f, w, q, curvature = stationary
    _, _, scale, rate = fold.constants(r, f, w, dt, curvature)
    scale *= sqrt(delta)
    rate *= delta**.25
    center = p.center(f)[1]
    q12 = inner_charge(r, f, w, dt)
    # A second slow coordinate using a spatial integral instead of a point.
    eps = 1e-6
    a, b = [inner_charge(r, p.solve(r, t, f), t, dt) for t in (w-eps, w+eps)]
    qscale = (a-b)/(2*eps)*sqrt(2*delta/curvature)
    assert qscale > 0
    target = q+delta
    stride = max(1, round(.01/rate))
    steps = round(stride/dt)
    assert abs(steps*dt-stride) < 1e-12
    max_steps = ceil(25/(rate*stride))

    def trial(ratio):
        key = (*grid, delta, ratio)
        t, profile = compact(stationary, dt, ratio*delta)
        prepared = p.charge(r, profile, t)*fold.factor(t, dt)
        axis, u, v, _ = p.complete(r, profile, t)
        omega = t*fold.factor(t, dt)*target/prepared
        cur, prev, _ = radial.start((axis, u, v, t, omega), dt, 0.)
        gamma = damping*(np.maximum(axis/width-.75, 0)*4)**2
        removed = np.zeros(1)
        start = (center-v[0])/scale
        peak, least = start, target
        entry = when = half = None
        exits, entered = [0, 0], [False, False]
        largest = 0.
        rows = []
        for j in range(max_steps+1):
            time = j*stride
            if j:
                cur, prev = radial.evolve(step, cur, prev, h, dt, steps, gamma, removed)
            density = 4*pi*h/dt*(prev[1]*cur[2]-prev[2]*cur[1])
            total = density.sum()
            loss = removed[0]*(4*pi*h)
            largest = max(largest, abs(total+loss-target))
            if not j:
                launch = total
            i = round(12/h)
            inside = density[:i].sum()+density[i]/2
            value = np.linalg.norm((4*cur[1:, 1]-.5*cur[1:, 2])/(3*h))
            y, z = (center-value)/scale, (q12-inside)/qscale
            peak, least = max(peak, y), min(least, inside)
            for k, x in enumerate((y, z)):
                if exits[k]:
                    continue
                if x >= 0:
                    entered[k] = True
                if entered[k] and (x > 2 or x < -.5):
                    exits[k] = 1 if x > 2 else -1
            if entered[0] and entry is None:
                entry = time
            if exits[0] and when is None:
                when = time
            if half is None and value <= center/2:
                half = time
            done = all(exits) and (exits[0] < 0 or half is not None)
            if ratio in (3.5, 4., 4.5) and (j % 10 == 0 or done):
                rows.append((*key, time, time*rate, value, inside, y, z))
            if done:
                break
        print(f"{grid} delta={delta:.3g} ratio={ratio:.5f} exits={exits} "
              f"tau={time*rate:.3f}", flush=True)
        row = (*key, q, prepared, launch, scale, rate, start, peak, *exits, entry, when,
               half, time, least, largest, loss)
        return exits[0], row, rows

    # First try fixed points on both sides. Only then refine the observed transition.
    ratios = [3.5, 4., 4.5]+[4+s*2.**(-k) for k in (3, 5, 7, 9) for s in (-1, 1)]
    outcomes = {}
    for ratio in ratios:
        outcomes[ratio], row, samples = trial(ratio)
        yield row, samples
    low = max(r for r in outcomes if outcomes[r] == -1)
    high = min(r for r in outcomes if outcomes[r] == 1)
    assert low < high
    for _ in range(4):
        mid = (low+high)/2
        status, row, samples = trial(mid)
        yield row, samples
        if not status:
            break
        if status < 0:
            low = mid
        else:
            high = mid


def main():
    step = radial.compile_radial()
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"tracks.csv").open("w", newline="") as b:
        summary, tracks = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        summary.writerow((KEY+" "+SUMMARY).split())
        tracks.writerow((KEY+" time tau center q12 y z").split())
        for grid, deltas in grids():
            stationary = fold.minimum(*grid[:3])
            for delta in deltas:
                for row, samples in experiment(step, grid, stationary, delta):
                    summary.writerow([None if x is None else f"{x:.15g}" for x in row])
                    for sample in samples:
                        tracks.writerow([f"{x:.13g}" for x in sample])
                    a.flush()
                    b.flush()


if __name__ == "__main__":
    main()
