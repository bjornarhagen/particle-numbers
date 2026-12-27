"""Give the same charge one through four turns, then release in 3D."""
from concurrent.futures import ThreadPoolExecutor
import os

import numpy as np

from binding import HERE, save
from disturb import disturb
from profiles import G, Q, load, prepare
from release import compile_solver, energy, pieces
from tracker import controls, pose, probe


def start(h, m, seed):
    u, v, radius = load(h, m)
    coord = (np.arange(2*len(u))+.5)*h-40
    xy = coord[:, None]+1j*coord
    rho = abs(xy)
    d = np.minimum(rho/h-.5, len(u)-1)
    j = np.minimum(d.astype(int), len(u)-2)
    t = (d-j)[..., None]

    def lift(a):
        half = (1-t)*a[j]+t*a[j+1]
        return np.concatenate((half[..., ::-1], half), axis=-1)

    r = np.hypot(rho[..., None], coord)
    taper = .5-.5*np.cos(np.pi*np.clip((40-r)/3, 0, 1))
    f = np.zeros((4,)+r.shape)
    f[0] = 1+(lift(u)-1)*taper
    amplitude = lift(v)*taper
    phase = (xy/rho)**m
    f[2] = amplitude*phase.real[..., None]
    f[3] = amplitude*phase.imag[..., None]
    # The four radii differ. Apply noise where each pattern carries power.
    window = abs(amplitude)/abs(amplitude).max()
    phase_max, scale = disturb(f, coord, seed, .05, window)
    return f, coord, radius, phase_max, scale


def run(step, case):
    h, m, seed = case
    f, coord, radius, phase_max, scale = start(h, m, seed)
    n = len(coord)
    dt = .4*h
    stride = round(5/dt)
    assert abs(stride*dt-5) < 1e-10

    def advance(cur, old, steps):
        step(n, h, dt, 0., steps, cur.ctypes.data, old.ctypes.data, G)
        return (old, cur) if steps % 2 else (cur, old)

    omega = Q/(h**3*np.sum(f[2:]**2))
    old = f.copy()
    advance(f, old, 1)
    old += f
    old *= .5
    old[2] += dt*omega*f[3]
    old[3] -= dt*omega*f[2]
    rows, images = [], []
    normal = np.array([0., 0., 1.])
    end = 300 if h == .625 else 180
    for time in range(0, end+1, 5):
        if time:
            f, old = advance(f, old, stride)
        q = (old[2]*f[3]-old[3]*f[2])*(h**3/dt)
        total = q.sum()
        if not abs(total-Q) < 1e-9*Q:
            raise ArithmeticError((case, time, total))
        p = f[2]**2+f[3]**2
        center, normal, gap, elongation = pose(p, coord, normal)
        circles = [probe(f[2:], h, center, normal, gap, radius+delta) for delta in (-1, 0, 1)]
        if time == 0:
            assert all(turns == m for minimum, turns in circles)
        e = None
        if time % 60 == 0:
            nxt = old.copy()
            advance(f, nxt, 1)
            e = energy(f, (nxt-old)/(2*dt), h)
            del nxt
        peak = p.max()
        rows.append((h, m, seed, time, radius, omega, phase_max, scale, total, e,
                     *center, *normal, gap, elongation, peak, pieces(p, peak/2),
                     pieces(p, peak/4), *np.ravel(circles)))
        images.append(h*p.sum(axis=2))
    np.savez_compressed(HERE/f"projection-{h}-{m}-{seed}.npz", power=images)
    print(f"3D release {case} completed.", flush=True)
    return rows


def simulate():
    step = compile_solver()
    cases = [(h, m, seed) for h, seed in ((.625, 1), (.625, 2), (.5, 1)) for m in range(1, 5)]
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
        for rows in pool.map(lambda case: run(step, case), cases):
            yield from rows


if __name__ == "__main__":
    controls()
    prepare()
    print("One through four turns prepared.", flush=True)
    save("releases.csv", "h m seed time r_peak initial_rate phase_max scale q_total energy "
         "x y z nx ny nz gap elongation peak_power pieces50 pieces25 "
         "min_inner turns_inner min_mid turns_mid min_outer turns_outer", simulate())
