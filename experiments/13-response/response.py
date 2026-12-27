"""Follow each concentration and give it opposite local phase gradients at time 40."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

import exchange
import track
from cloud import HERE, Q, compile_solver, energy, initial


START, END = 40, 100
BASE = (.75, 45)
K = .12
CASES = [(*BASE, seed) for seed in range(1, 9)]
CASES += [(.75, 30, 1), (.75, 60, 1), (.5, 45, 1)]
BRANCHES = (("none", 0), ("small", 1), ("small", -1), ("large", 1), ("large", -1))
LABELS = "small", "large"


def patch(coord, center, radius):
    """Indices of sites within the ball and their squared distances."""
    slices = [np.flatnonzero(abs(coord-x) <= radius) for x in center]
    x, y, z = np.ix_(*(coord[s]-c for s, c in zip(slices, center)))
    r2 = x*x+y*y+z*z
    inside = np.nonzero(r2 <= radius**2)
    return tuple(s[i] for s, i in zip(slices, inside)), r2[inside]


def kick(pair, coord, center, sign):
    """Apply the same local phase to both layers, preserving every cell's charge."""
    sites, r2 = patch(coord, center, 8)
    envelope = .5+.5*np.cos(np.pi*np.clip((np.sqrt(r2)-4)/4, 0, 1))
    theta = -sign*K*(coord[sites[2]]-center[2])*envelope
    c, s = np.cos(theta), np.sin(theta)
    for f in pair:
        a, b = f[2][sites], f[3][sites]
        f[2][sites], f[3][sites] = c*a-s*b, s*a+c*b
    return np.max(abs(theta))


def run(step, case):
    h, width, seed = case
    dt = .2 if h == .5 else .25
    n = round(2*width/h)
    coord = h*(np.arange(n)+.5)-width
    end = 80 if width == 30 else END

    def advance(f, old, steps):
        step(n, h, dt, 0., steps, f.ctypes.data, old.ctypes.data, 4.5)
        return (old, f) if steps % 2 else (f, old)

    def charge(f, old):
        return (old[2]*f[3]-old[3]*f[2])*(h**3/dt)

    def centered_energy(f, old):
        nxt = old.copy()
        advance(f, nxt, 1)
        nxt -= old
        nxt /= 2*dt
        return energy(f, nxt, h, 4.5)

    f, _ = initial(coord, "offset", seed)
    old = f.copy()
    advance(f, old, 1)
    old += f
    old *= .5
    old[2] += dt*f[3]
    old[3] -= dt*f[2]
    saved = advance(f, old, round(START/dt))
    del f, old
    q0 = charge(*saved)
    power0 = saved[0][2]**2+saved[0][3]**2
    centers0 = track.initial_centers(power0, q0, coord)
    assert np.linalg.norm(centers0[0]-centers0[1]) >= 16
    charges0 = [q0[patch(coord, c, 8)[0]].sum() for c in centers0]
    plane = exchange.Exchange(coord, centers0, dt)
    observations, flows, launches, reference = [], [], [], {}
    for target, sign in BRANCHES:
        f, old = (layer.copy() for layer in saved)
        angle = 0.
        if sign:
            angle = kick((f, old), coord, centers0[LABELS.index(target)], sign)
        dq = np.max(abs(charge(f, old)-q0))
        dp = np.max(abs(f[2]**2+f[3]**2-power0))
        assert dq < 1e-12 and dp < 1e-12
        first_energy = centered_energy(f, old)
        meter = plane if not sign else None
        if meter:
            first_q = meter.first(q0)
        frames = []
        for t in range(START, end+1, 2):
            if t > START:
                if meter:
                    for _ in range(round(2/dt)):
                        meter.observe(f)
                        f, old = advance(f, old, 1)
                else:
                    f, old = advance(f, old, round(2/dt))
            p = f[2]**2+f[3]**2
            q = charge(f, old)
            total = q.sum()
            assert abs(total/Q-1) < 1e-9
            if meter:
                first = meter.first(q)
                residual = first-first_q+meter.forward-meter.backward
                assert abs(residual/Q) < 1e-9
                flows.append((*case, t, first, meter.forward, meter.backward, residual))
            centers = track.follow(p, coord, plane.mask)
            distance = np.linalg.norm(centers[1]-centers[0])
            for name, center in zip(LABELS, centers):
                sites, r2 = patch(coord, center, 8)
                near = r2 <= 36
                local = tuple(axis[near] for axis in sites)
                q6, q8 = q[local].sum(), q[sites].sum()
                v = f[2][local]+1j*f[3][local]
                mean = v.mean()
                coherence = abs(mean)/abs(v).mean()
                if not sign:
                    reference[t, name] = local, v, sites
                ref_sites, ref_v, fixed = reference[t, name]
                current = f[2][ref_sites]+1j*f[3][ref_sites]
                scale = np.sum(abs(ref_v)**2)
                field_change = np.sqrt(np.sum(abs(current-ref_v)**2)/scale)
                power_change = np.sum(abs(abs(current)**2-abs(ref_v)**2))/scale
                z_charge = np.average(coord[fixed[2]], weights=q[fixed])
                clearance = width-abs(center).max()
                observations.append((*case, target, sign, t, name, *center, distance, clearance,
                                     total, q6, q8, p[local].max(), mean.real, mean.imag, coherence,
                                     field_change, power_change, z_charge))
            if case[:2] == BASE and seed in (1, 5):
                frames.append(h*p.sum(axis=1))
        final_energy = centered_energy(f, old)
        launches.append((*case, target, sign, angle, dq, dp, first_energy, final_energy,
                         *centers0.ravel(), *charges0))
        if frames:
            np.savez_compressed(HERE/f"side-{seed}-{target}-{sign}.npz", power=frames)
        print(f"Completed {case}, {target} {sign:+d}.", flush=True)
        del f, old
    return observations, flows, launches


def main():
    track.controls()
    exchange.controls()
    step = compile_solver()
    headers = (
        "target sign time name x y z separation clearance total q6 q8 peak mean_re mean_im "
        "coherence field_change power_change z_charge",
        "time first forward backward residual",
        "target sign angle max_dq max_dp energy40 energy_end xs ys zs xl yl zl qs ql",
    )
    with (HERE/"tracks.csv").open("w", newline="") as tracks, \
         (HERE/"balance.csv").open("w", newline="") as balance, \
         (HERE/"kicks.csv").open("w", newline="") as kicks:
        files = tracks, balance, kicks
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for writer, header in zip(writers, headers):
            writer.writerow(("h width seed "+header).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for batch in pool.map(lambda case: run(step, case), CASES):
                for writer, file, rows in zip(writers, files, batch):
                    for row in rows:
                        writer.writerow([x if isinstance(x, str) else f"{x:.12g}" for x in row])
                    file.flush()


if __name__ == "__main__":
    main()
