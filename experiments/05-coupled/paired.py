"""Compare identical kicks with and without coupling. Run via python run.py 5."""
import csv
import ctypes as C
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
from pathlib import Path
import subprocess

# The runner stages the original detector and kick generator beside this file.
HERE = Path(__file__).resolve().parent
if not (HERE / "field.py").exists():
    raise SystemExit("Use python run.py 5 from the project root to include experiment 02.")

from study import FIRST, T, circles, trilinear
from field import BETA, L, Box, build, components, kick
import numpy as np


@lru_cache(None)
def solver():
    step = C.CDLL(str(HERE / "coupled.so")).coupled
    i, d, p = C.c_int, C.c_double, C.c_void_p
    step.argtypes = [i, d, d, d, i, p, p, d]
    step.restype = None
    return step


def snapshots(seed, n, g, times):
    h = L/n
    dt = .4*h
    old = np.zeros((4, n, n, n))
    old[0] = 1
    cur = old.copy()
    # At t=0 all forces except friction vanish. Taylor step as in 02.
    factor = dt*(1-.5*BETA*dt)
    cur[1] = factor*kick(seed, n)
    cur[2] = factor*.001*kick(seed+1000, n)
    cur[3] = factor*.001*kick(seed+2000, n)
    index = 1
    for time in times:
        target = round(time/dt)
        steps = target-index
        assert steps >= 0 and abs(target*dt-time) < 1e-7
        solver()(n, h, dt, BETA, steps, cur.ctypes.data, old.ctypes.data, g)
        if steps % 2:
            cur, old = old, cur
        index = target
        if not np.isfinite(cur).all():
            raise FloatingPointError((seed, n, g, time))
        yield time, cur[:2], cur[2:]


def winding(z):
    """Reject weak signals or under-resolved phase. Include the closing bond."""
    if abs(z).min() < .01:
        return None
    turns = []
    for samples in (z, z[::2]):
        angles = np.angle(np.roll(samples, -1)*samples.conj())
        if abs(angles).max() >= np.pi/2:
            return None
        turns.append(round(angles.sum()/(2*np.pi)))
    return turns[0] if turns[0] == turns[1] else None


def sample(path, v):
    """Equal arc intervals no longer than one quarter of a grid cell."""
    h = L/v.shape[-1]
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    count = 2*int(np.ceil(2*s[-1]/h))
    at = np.arange(count)*(s[-1]/count)
    points = np.stack([np.interp(at, s, x) for x in path.T], axis=1)
    return s[-1], points, trilinear(v, points)


def measure(u, v):
    curves = components(u)
    closed = sum(c["closed"] for c in curves)
    paths = [c["path"] for c in curves if c["interior"]]
    # The transverse winding filter uses u. Only then sample v along the core.
    good = circles(u, paths)
    total_length = power = 0.
    zero = nonzero = unresolved = 0
    for path, passed in zip(paths, good):
        if not passed:
            continue
        length, _, z = sample(path, v)
        power += length*np.mean(abs(z)**2)
        total_length += length
        turns = winding(z)
        if turns is None:
            unresolved += 1
        elif turns == 0:
            zero += 1
        else:
            nonzero += 1
    core = f"{np.sqrt(power/total_length):.9g}" if total_length else ""
    mask = u[0]**2+u[1]**2 >= .9**2
    bulk = np.sqrt(np.mean((v[0]**2+v[1]**2)[mask]))
    return closed, zero+nonzero+unresolved, core, f"{bulk:.9g}", zero, nonzero, unresolved


def controls():
    baseline = Box(FIRST, 64, strength=1.)
    for t, u, v in snapshots(FIRST, 64, 0, (1, 4)):
        np.testing.assert_allclose(u, baseline.at(t), rtol=0, atol=1e-12)
        assert np.any(v)
    z = np.exp(2j*np.pi*np.arange(64)/64)
    assert winding(z) == 1 and winding(z.conj()) == -1
    assert winding(z**0) == 0
    assert winding(.001*z) is None and winding(z**10) is None


def simulate(job):
    seed, n, g = job
    return [[seed, n, g, t, *measure(u, v)]
            for t, u, v in snapshots(seed, n, g, T[:18])]


def main():
    build()
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                    "-ffp-contract=off", "-shared", "-fPIC", str(HERE / "coupled.cpp"),
                    "-o", str(HERE / "coupled.so")], check=True)
    controls()
    print("Uncoupled baseline and longitudinal winding checks passed.", flush=True)
    jobs = [(FIRST+i, n, g) for n, count in [(64, 8), (128, 4)]
            for i in range(count) for g in (0, 4)]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool, \
            (HERE / "paired.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("seed sites_per_axis g time closed_loops verified_loops "
                        "core_rms bulk_rms zero_turns nonzero_turns unresolved".split())
        for i, rows in enumerate(pool.map(simulate, jobs), 1):
            writer.writerows(rows)
            out.flush()
            if i % 4 == 0:
                print(f"Completed {i} of {len(jobs)} boxes", flush=True)


if __name__ == "__main__":
    main()
