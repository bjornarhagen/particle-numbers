"""Conjugate radial phase gradients in fully 3D, uneven clouds."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

from disturb import noise
from escape import HERE, Window, compile_solver, compile_sponge, write
import profiles


BASE = (1., 60, .25, 40, .6)
KEY = "h width dt inner gamma q0 branch seed kick"
COLUMNS = ("time q q_sink energy half work defect q_error h_error q12 q30 "
           "max12 peak x y z")


def cases():
    for q in (80, 70):
        for seed in (1, 5, 8):
            for kick in (.08, -.08):
                yield *BASE, q, "diffuse", seed, kick
        yield *BASE, q, "diffuse", 1, 0.
        for kick in (.08, -.08):
            yield *BASE, q, "compact", 1, kick
    for kick in (.04, -.04):
        yield *BASE, 80, "diffuse", 1, kick
    for grid in ((1., 72, .25, 52, .6), (1., 60, .125, 40, .6),
                 (.75, 60, .25, 40, .6)):
        for kick in (.08, -.08):
            yield *grid, 80, "diffuse", 1, kick


def initial(coupled, key):
    h, width, dt, inner, gamma, q, branch, seed, kick = key
    n = round(2*width/h)
    coord = (np.arange(n)+.5)*h-width
    r2 = coord[:, None, None]**2+coord[None, :, None]**2+coord[None, None, :]**2
    r = np.sqrt(r2)
    # Match the frequency convention of the radial releases before interpolation.
    target = q
    for _ in range(5):
        axis, first, second, w = profiles.at_charge(target, branch)
        target = q/np.sqrt(1-(w*dt/2)**2)
    window = .5+.5*np.cos(np.pi*np.clip((r-50)/8, 0, 1))
    u = 1+(np.interp(r, axis, first)-1)*window
    v = np.interp(r, axis, second)*window
    if seed:
        a, b, _ = noise(coord, seed)
        v *= 1+.025*np.tanh(a)
        angle = .012*np.tanh(b)
    else:
        angle = 0.
    phase = kick*r2/(100+r2)
    f = np.array([u*np.cos(angle), u*np.sin(angle), v*np.cos(phase), v*np.sin(phase)])
    omega = q/(np.sum(v*v)*h**3)
    old = f.copy()
    coupled(n, h, dt, 0., 1, f.ctypes.data, old.ctypes.data, 4.5)
    old += f
    old *= .5
    old[2] += dt*omega*f[3]
    old[3] -= dt*omega*f[2]
    return f, old, r2, omega


def run(step, coupled, key):
    h, width, dt, inner, gamma, q, branch, seed, kick = key
    f, old, r2, omega = initial(coupled, key)
    trial = Window(step, f, old, key[:5])
    assert abs(trial.q0-q) < 1e-8
    start = (*key, omega, trial.q0, trial.e0, trial.half0)
    near, far = r2 <= 144, r2 <= 900
    del r2
    replay = key[:5] == BASE and seed == 1 and abs(kick) == .08
    rows, frames = [], []
    for t in range(0, 1601, 20):
        if t:
            trial.advance(20)
        row, image = trial.sample(t, move=False)
        field_q = trial.charges()
        if replay:
            frames.append(image)
        rows.append((*key, t, row[1], row[2], *row[4:8], *row[9:11], field_q[near].sum(),
                     field_q[far].sum(), row[21], row[20], *row[11:14]))
        if t in (800, 1600):
            print(f"{key} at {t}, Q12={rows[-1][-7]:.3f}, Q30={rows[-1][-6]:.3f}",
                  flush=True)
    if replay:
        direction = "in" if kick > 0 else "out"
        np.savez_compressed(HERE/f"pulse-{q}-{branch}-{direction}.npz", power=frames)
    return start, rows


def main():
    step, coupled = compile_sponge(), compile_solver()
    with (HERE/"starts.csv").open("w", newline="") as a, \
         (HERE/"history.csv").open("w", newline="") as b:
        s, w = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        s.writerow((KEY+" omega q e half").split())
        w.writerow((KEY+" "+COLUMNS).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for start, rows in pool.map(lambda key: run(step, coupled, key), cases()):
                write(s, start)
                for row in rows:
                    write(w, row)
                a.flush()
                b.flush()


if __name__ == "__main__":
    main()
