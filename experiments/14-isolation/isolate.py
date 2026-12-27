"""Place each concentration alone in a vacuum and repeat with linear waves."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

import linear
from cloud import HERE, compile_solver, energy, initial
from track import initial_centers


BASE = (.75, 45, .25)
CASES = [(*BASE, seed) for seed in range(1, 9)]
CASES += [(.75, 60, .25, 1), (.75, 45, .125, 1), (.5, 45, .2, 1)]
NAMES = ("small", "large")


def max_cube(q, length):
    """Largest signed charge in any grid-aligned cube of this many cells."""
    for axis in range(3):
        a = np.moveaxis(q, axis, 0)
        sums = np.empty((len(a)+1, *a.shape[1:]))
        sums[0] = 0.
        np.cumsum(a, axis=0, out=sums[1:])
        q = np.moveaxis(sums[length:]-sums[:-length], 0, axis)
    return q.max()


def controls():
    q = np.random.default_rng(14).normal(size=(7, 7, 7))
    for n in (1, 3, 7):
        brute = max(q[i:i+n, j:j+n, k:k+n].sum()
                    for i, j, k in np.ndindex((8-n,)*3))
        np.testing.assert_allclose(max_cube(q, n), brute, atol=1e-12)


def charge(f, old, h, dt):
    return (old[2]*f[3]-old[3]*f[2])*(h**3/dt)


def evolve(step, f, old, h, dt, steps):
    step(f.shape[1], h, dt, 0., steps, f.ctypes.data, old.ctypes.data, 4.5)
    return (old, f) if steps % 2 else (f, old)


def source(step, coord, seed, dt):
    h = coord[1]-coord[0]
    f, _ = initial(coord, "offset", seed)
    old = f.copy()
    evolve(step, f, old, h, dt, 1)
    old += f
    old *= .5
    old[2] += dt*f[3]
    old[3] -= dt*f[2]
    f, old = evolve(step, f, old, h, dt, round(40/dt))
    q = charge(f, old, h, dt)
    centers = initial_centers(f[2]**2+f[3]**2, q, coord)
    assert np.linalg.norm(centers[1]-centers[0]) > 16
    return f, old, q, centers


def extract(layers, coord, center, outer):
    """Translate by integer cells. Retain the two layers exactly inside radius 8."""
    h = coord[1]-coord[0]
    shift = np.rint(center/h).astype(int)
    assert abs(center).max()+outer < len(coord)*h/2
    src = [np.flatnonzero(abs(coord-c) <= outer) for c in center]
    dst = [idx-d for idx, d in zip(src, shift)]
    x, y, z = np.ix_(*(coord[idx]-c for idx, c in zip(src, center)))
    radius = np.sqrt(x*x+y*y+z*z)
    weight = .5+.5*np.cos(np.pi*np.clip((radius-8)/(outer-8), 0, 1))
    orig, dest = (np.ix_(*indices) for indices in (src, dst))
    f, old, q = layers
    copies = []
    for layer in (f, old):
        out = np.zeros_like(layer)
        out[0] = 1
        for d in range(4):
            out[d][dest] = weight*layer[d][orig]
        out[0][dest] += 1-weight
        copies.append(out)
    return copies, (q[orig]*weight**2).sum()


def diagnostic(step, f, old, h, dt, mode):
    nxt = old.copy()
    evolve(step, f, nxt, h, dt, 1)
    nxt -= old
    nxt /= 2*dt
    q_center = (f[2]*nxt[3]-f[3]*nxt[2]).sum()*h**3
    if mode == "coupled":
        e = energy(f, nxt, h, 4.5)
    else:
        bulk = np.sum(nxt[2:]**2)+np.sum(f[2:]**2)
        gradient = sum(np.sum(np.diff(f[2:], axis=k)**2) for k in (1, 2, 3))
        e = .5*h*(h*h*bulk+gradient)
    return e, q_center


def run(coupled, free, case):
    h, width, dt, seed = case
    n = round(2*width/h)
    coord = (np.arange(n)+.5)*h-width
    *layers, centers = source(coupled, coord, seed, dt)
    starts, rows = [], []
    radii = (14, 12, 16) if case[:3] == BASE and seed in (1, 5) else (14,)
    for name, center in zip(NAMES, centers):
        for radius in radii:
            for mode, step in (("coupled", coupled), ("free", free)):
                key = (*case, name, radius, mode)
                (f, old), expected = extract(layers, coord, center, radius)
                starts.append((*key, *center, expected))
                replay = radius == 14 and case[:3] == BASE and seed in (1, 5)
                frames, fractions = [], []
                last = 40
                for t in range(40, 101, 2 if replay else 20):
                    if last != t:
                        f, old = evolve(step, f, old, h, dt, round((t-last)/dt))
                        last = t
                    if replay:
                        frames.append(h*(f[2]**2+f[3]**2).sum(axis=2))
                    q = charge(f, old, h, dt)
                    total = q.sum()
                    assert abs(total/expected-1) < 1e-9
                    fraction = max_cube(q, round(12/h))/total
                    if replay:
                        fractions.append(fraction)
                    if t % 20:
                        del q
                        continue
                    e, centered = diagnostic(step, f, old, h, dt, mode)
                    assert abs(centered/expected-1) < 1e-9
                    p = f[2]**2+f[3]**2
                    volume = h**3*p.sum()**2/np.sum(p*p)
                    wide = max_cube(q, round(18/h))/total
                    rows.append((*key, t, total, centered, e, e/total, p.max(), volume, fraction, wide))
                    del p, q
                if replay:
                    np.savez_compressed(HERE/f"alone-{seed}-{name}-{mode}.npz",
                                        power=frames, max12=fractions)
                del f, old
            print(f"Completed {case}, {name}, outer radius {radius}.", flush=True)
    return starts, rows


def main():
    controls()
    coupled, free = compile_solver(), linear.compile_linear()
    linear.controls(free)
    prefix = "h width dt seed name outer mode "
    with (HERE/"starts.csv").open("w", newline="") as starts, \
         (HERE/"history.csv").open("w", newline="") as history:
        files = starts, history
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        writers[0].writerow((prefix+"x y z expected").split())
        writers[1].writerow((prefix+"time q centered energy e_over_q peak volume max12 max18").split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for batch in pool.map(lambda case: run(coupled, free, case), CASES):
                for writer, file, rows in zip(writers, files, batch):
                    for row in rows:
                        writer.writerow([x if isinstance(x, str) else f"{x:.12g}" for x in row])
                    file.flush()


if __name__ == "__main__":
    main()
