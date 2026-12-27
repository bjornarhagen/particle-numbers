"""Release one-turn profiles with paired, asymmetric disturbances. Use python run.py 8."""
from concurrent.futures import ThreadPoolExecutor
import os

import numpy as np

import binding
from binding import HERE, save
from release import G, cartesian, compile_solver, energy, pieces, winding
from tracker import controls, pose, probe


CHARGES = tuple(range(300, 501, 25))
SEEDS = (1, 2, 3)


def horizon(case):
    h, width, q, seed, epsilon, ratio = case
    if q in (350, 375, 400, 425) or (q == 500 and seed == 1 and
                                   (h, width, epsilon, ratio) == (.5, 24, .05, .4)):
        return 600
    return 240


def noise(coord, seed, window=None):
    """Same physical plane waves on every grid, tapered to zero at r=16 by default."""
    rng = np.random.default_rng(seed)
    x, y, z = coord[:, None, None], coord[None, :, None], coord[None, None, :]
    if window is None:
        window = np.maximum(1-(x*x+y*y+z*z)/16**2, 0)**3
    for _ in range(3):
        field = np.zeros_like(window)
        for _ in range(12):
            k = rng.normal(size=3)
            a, b, c = k*rng.uniform(.2, .8)/np.linalg.norm(k)
            field += np.sin((a*x+b*y)+c*z+rng.uniform(0, 2*np.pi))
        yield field*window*np.sqrt(2/12)


def disturb(f, coord, seed, epsilon, window=None):
    # A phase change on u and an additive perturbation of both components of v.
    # Adding rather than multiplying allows the zero on the original axis to move.
    phase, a, b = noise(coord, seed, window)
    phase *= epsilon
    f[1] = f[0]*np.sin(phase)
    f[0] *= np.cos(phase)
    inertia = np.sum(f[2:]**2)
    scale = epsilon*np.sqrt(inertia/(np.sum(a*a)+np.sum(b*b)))
    f[2] += scale*a
    f[3] += scale*b
    return abs(phase).max(), scale


def trials():
    # Test the apparent crossover again on a finer mesh and in a wider box.
    for h, width in ((.375, 24), (.5, 32)):
        yield h, width, 400, 1, .05, .4
    for seed in SEEDS:
        for q in CHARGES:
            yield .5, 24, q, seed, .05, .4
    for q in (300, 500):
        for h, width, epsilon, ratio in ((.375, 24, .05, .4), (.5, 32, .05, .4),
                                          (.5, 24, .05, .2), (.5, 24, .025, .4)):
            yield h, width, q, 1, epsilon, ratio


def prepare():
    for h, width, q in dict.fromkeys(case[:3] for case in trials()):
        f, metrics = binding.relax(h, width, G, q, False)
        np.save(HERE/f"profile-{h}-{width}-{q}.npy", f[[0, 2]])
        yield h, width, q, *metrics


def charge_share(q, center, coord, width, charge):
    if max(abs(center))+12 > width:
        return None
    x, y, z = [(coord-c)**2 for c in center]
    inside = x[:, None, None] + y[None, :, None] + z[None, None, :] <= 12**2
    return q[inside].sum()/charge


def run(step, case):
    h, width, charge, seed, epsilon, ratio = case
    f, _, fixed = cartesian(h, width, charge, 0)
    n, dt = len(fixed), ratio*h
    coord = (np.arange(n)+.5)*h-width
    phase_max, scale = disturb(f, coord, seed, epsilon)

    def advance(cur, old, steps):
        step(n, h, dt, 0., steps, cur.ctypes.data, old.ctypes.data, G)
        return (old, cur) if steps % 2 else (cur, old)

    # Same centered Taylor start as 07, recomputing the speed after perturbation.
    omega = charge/(h**3*np.sum(f[2:]**2))
    old = f.copy()
    advance(f, old, 1)
    old += f
    old *= .5
    old[2] += dt*omega*f[3]
    old[3] -= dt*omega*f[2]
    stride = round(3/dt)
    assert abs(stride*dt-3) < 1e-10
    normal = np.array([0., 0., 1.])
    rows, images = [], []
    for time in range(0, horizon(case)+1, 3):
        if time:
            f, old = advance(f, old, stride)
        q = (old[2]*f[3]-old[3]*f[2])*(h**3/dt)
        total = q.sum()
        if not abs(total-charge) < 1e-9*charge:
            raise ArithmeticError((case, time, total))
        p = f[2]**2+f[3]**2
        center, normal, gap, elongation = pose(p, coord, normal)
        inside = charge_share(q, center, coord, width, charge)
        circles = [probe(f[2:], h, center, normal, gap, r) for r in (4, 5, 6)]
        e = None
        if time % 60 == 0:
            nxt = old.copy()
            advance(f, nxt, 1)
            e = energy(f, (nxt-old)/(2*dt), h)
        peak = p.max()
        rows.append((*case, time, omega, phase_max, scale, total, e, q[fixed].sum()/charge,
                     inside, *center, *normal, gap, elongation, peak, pieces(p, peak/2),
                     pieces(p, peak/4), *winding(f[2:], h), *np.ravel(circles, order="C")))
        if h == .5 and width == 24 and epsilon == .05 and ratio == .4:
            images.append(h*p.sum(axis=2))
    if images:
        np.savez_compressed(HERE/f"projection-{charge}-{seed}.npz", power=images)
    print(f"3D release {case} completed.", flush=True)
    return rows


def simulate():
    step = compile_solver()
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "3"))) as pool:
        for rows in pool.map(lambda case: run(step, case), trials()):
            yield from rows


if __name__ == "__main__":
    controls()
    save("starts.csv", "h width charge omega e_over_q inside12 rings min_u peak_v edge_v residual",
         prepare())
    print("One-turn profiles ready.", flush=True)
    save("trials.csv", "h width charge seed epsilon dt_over_h time initial_rate phase_max "
         "scale q_total energy fixed12 moving12 x y z nx ny nz gap elongation peak_power "
         "pieces50 pieces25 min_fixed fixed_turns min4 turns4 min5 turns5 min6 turns6", simulate())
