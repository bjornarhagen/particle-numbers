"""Follow the matched phase path and refine changes in region count at time 40."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

from bridge import compile_bridge, controls
from cloud import BASE, HERE, Q, compile_solver, energy
from pathway import prepare
from release import pieces


TIMES = (32, 40, 48, 56)
DEPTH = 6
CASES = [(*BASE, 1), (*BASE, 5), (.5, 30, 1), (.75, 39, 1)]
CASES += [(*BASE, seed) for seed in (2, 3, 4, 6, 7, 8)]


def launch(step, measure, path, s, times):
    """The same undamped solver, start and energy check as experiments 10 and 11."""
    n = len(path.coord)
    h = path.h
    dt = .25 if h == .75 else .2
    f, jump, p, error = path.at(s)
    velocity = np.zeros_like(f)
    velocity[2], velocity[3] = -f[3], f[2]
    e0 = energy(f, velocity, h, 4.5)

    def evolve(now, prev, steps):
        step(n, h, dt, 0., steps, now.ctypes.data, prev.ctypes.data, 4.5)
        return (prev, now) if steps % 2 else (now, prev)

    old = f.copy()
    evolve(f, old, 1)
    old += f
    old *= .5
    old -= dt*velocity
    del velocity
    last = 0
    rows = []
    for t in times:
        steps = round((t-last)/dt)
        assert abs(steps*dt-(t-last)) < 1e-10
        f, old = evolve(f, old, steps)
        last = t
        q = (old[2]*f[3]-old[3]*f[2]).sum()*(h**3/dt)
        assert abs(q/Q-1) < 1e-9
        power = f[2]**2+f[3]**2
        peak = power.max()
        metrics = measure(power, h)
        relative = None
        if t == 40:
            nxt = old.copy()
            evolve(f, nxt, 1)
            relative = energy(f, (nxt-old)/(2*dt), h, 4.5)/e0-1
            del nxt
            # Independent flood fill at the two original cutoffs.
            assert tuple(metrics[1:3]) == (pieces(power, peak/4), pieces(power, peak/2))
            split = min(metrics[1:3]) > 1
            snapshot = power
        rows.append((t, q, relative, peak, *metrics))
    return (jump, e0/Q, error, *p), rows, (s, split, snapshot)


def bracket(side, inside, outside, run):
    """Compare complete 3D power arrays on both sides of a counting boundary."""
    for depth in range(DEPTH+1):
        si, split, a = inside
        so, other_split, b = outside
        assert split and not other_split and abs(si) < abs(so)
        tv = .5*np.sum(np.abs(a/a.sum()-b/b.sum()))
        sup = np.max(np.abs(a-b))/max(a.max(), b.max())
        yield (side, depth, si, so, tv, sup)
        if depth < DEPTH:
            mid = run((si+so)/2, depth+1)
            if mid[1]:
                inside = mid
            else:
                outside = mid


def sweep(step, measure, case):
    h, width, seed = case
    path = prepare(*case)
    dense = (h, width) == BASE and seed in (1, 5)
    divisions = 40 if dense else 10
    starts, history, brackets, images = [], [], [], {}

    def run(s, depth=0):
        first, rows, state = launch(step, measure, path, s, (40,) if depth else TIMES)
        starts.append((*case, s, depth, *first))
        assert abs(first[1]-starts[0][6]) < 2e-11  # E/Q of the s = 0 start
        history.extend((*case, s, *r) for r in rows)
        if dense:
            images[s] = state[2].sum(axis=2)*h, state[2].max(axis=2)
        return state

    origin = run(0.)
    assert origin[1]
    for side in (-1, 1):
        previous, found = origin, False
        for i in range(1, divisions+1):
            current = run(side*i/divisions)
            if not current[1] and not found:
                found = True
                for row in bracket(side, previous, current, run):
                    brackets.append((*case, *row))
            previous = current
        assert found and not previous[1]
        print(f"Completed {case}, side {side:+d}.", flush=True)
    if images:
        power, maximum = zip(*(images[s] for s in sorted(images)))
        np.savez_compressed(HERE/f"sweep-{seed}.npz", s=sorted(images),
                            power=power, maximum=maximum)
    return sorted(starts), sorted(history), brackets


def main():
    measure = compile_bridge()
    controls(measure)
    step = compile_solver()
    headers = (
        "h width seed s depth max_jump e_over_q error x y z yz zx xy beta",
        "h width seed s time q_total energy_change peak n10 n25 n50 n75 "
        "second saddle bridge prominence distance",
        "h width seed side depth split_s other_s tv max_difference",
    )
    with (HERE/"starts.csv").open("w", newline="") as starts, \
         (HERE/"history.csv").open("w", newline="") as history, \
         (HERE/"brackets.csv").open("w", newline="") as brackets:
        files = starts, history, brackets
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for writer, header in zip(writers, headers):
            writer.writerow(header.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "3"))) as pool:
            for batch in pool.map(lambda case: sweep(step, measure, case), CASES):
                for writer, file, rows in zip(writers, files, batch):
                    for row in rows:
                        writer.writerow([None if x is None else f"{x:.12g}" for x in row])
                    file.flush()


if __name__ == "__main__":
    main()
