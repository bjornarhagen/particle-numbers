"""Sweep the same disturbances on three meshes, then perturb survivors."""
from concurrent.futures import ProcessPoolExecutor
import os
import csv
from collections import Counter

import numpy as np
from model import HERE, FIELDS, build, lengths, initial, evolve, equilibrium

KICK = 2.2
DURATION = 500


def classify(obs):
    time, length, turns, amplitude, angle, pressure, kinetic, energy = obs[-1]
    if length <= 2.0:
        return "cutoff"
    if (abs(pressure) < 1e-5 and kinetic < 1e-6 and amplitude > .5
            and angle < .3 and abs(obs[-21,1]-length) < .01):
        return "settled"
    return "unresolved"


def record(idx, factor, case, n, tension, obs):
    status = classify(obs)
    prediction = equilibrium(round(obs[-1,2]), tension, n) if status == "settled" else None
    return [idx, factor, case, n, tension, round(obs[0,1],9), status,
            *[f"{x:.11g}" for x in obs[-1]], "" if prediction is None else f"{prediction:.11g}",
            f"{np.diff(obs[:,-1]).max()/obs[0,-1]:.9g}"]


def trajectories(idx, L, factor):
    u, v = initial(idx, L, factor, KICK)
    n = u.shape[1]
    for tension in (.04, .10):
        obs, final = evolve(L, tension, u, v, DURATION, refine=factor)
        yield "start", n, tension, obs
        if tension != .04 or classify(obs) != "settled" or factor != 4:
            continue
        # Separate restarts with the same field and zero velocity. Reset the
        # reference mass to each new length. No new winding is assigned.
        for name, scale, new_tension in [("squeeze", .8, .04), ("stretch", 1.2, .04),
                                  ("tighten", 1., .06), ("overload", 1., .10)]:
            perturbed, _ = evolve(obs[-1,1]*scale, new_tension, final, duration=DURATION, refine=factor)
            yield name, n, new_tension, perturbed
        # Redistribute a small transverse nudge identically across two tests.
        tilted = np.vstack([final, np.zeros(n)])
        kick = np.zeros_like(tilted)
        kick[2] = np.random.default_rng(99991+idx).normal(0,.001,n)
        for case, k in [("free_tilt",0.), ("limited_tilt",.15)]:
            obs3, _ = evolve(obs[-1,1], .04, tilted, kick, DURATION, refine=factor, penalty=k)
            yield case, n, .04, obs3


def simulate(args):
    idx, L, factor = args
    return [record(idx, factor, *result) for result in trajectories(idx, L, factor)]


def main():
    build()
    inputs = lengths()
    jobs = [(idx, L, f) for f in (1,2,4) for idx,L in inputs]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("WORKERS","5"))) as pool, \
            open(HERE / "results.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["id","mesh_factor","case","sites","tension","initial_length",
                    "status",*FIELDS,"predicted_length","max_relative_energy_rise"])
        counter = Counter()
        for j, runs in enumerate(pool.map(simulate, jobs, chunksize=3)):
            w.writerows(runs)
            for r in runs:
                counter[r[1],r[2],r[4],r[6],abs(round(float(r[9])))] += 1
            if (j+1) % len(inputs) == 0:
                print(*sorted(counter.items()),sep="\n",flush=True)
                out.flush()
                counter.clear()


if __name__ == "__main__":
    main()
