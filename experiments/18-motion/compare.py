"""How well does a steadily rotating sphere explain a moving 3D remnant?"""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

from escape import BASE, HERE, centroid, compile_solver, compile_sponge, prepare, write
import profiles


KEY = "h width dt inner gamma seed name time"
MOTION = ("q centered energy px py pz px4 py4 pz4 e_over_q m_over_q m4_over_q "
          "x y z q12 peak")
SHAPE = ("omega rest_over_q predicted_peak ratio_m amplitude_error u_error "
         "field_error flat_error coherence")


def cases():
    for seed in (1, 5, 2, 3, 4, 6, 7, 8):
        yield *BASE, seed, "small"
        if seed in (1, 5):
            yield *BASE, seed, "large"
    for grid in ((.75, 45, .125, 24, .8), (.5, 45, .2, 24, .8)):
        for seed in (1, 5):
            yield *grid, seed, "small"
    yield .375, 45, .125, 24, .8, 1, "small"
    # Follow the two near-threshold main runs and test the weakest with
    # a more distant absorbing layer and a separate time-step check.
    yield .75, 57, .25, 33, .8, 7, "small"
    yield .75, 45, .125, 24, .8, 7, "small"


def group(key):
    if key[5] in (6, 7):
        return "late"
    return "fine" if key[0] < .75 else "base"


def momentum(f, velocity, h):
    """Two centered stencils for the same integral, with mirrored wall values."""
    p2, p4 = np.zeros(3), np.zeros(3)
    for a, s in zip(f, velocity):
        if not np.any(s):
            continue
        for axis in range(3):
            x = np.moveaxis(a, axis, 0)
            v = np.moveaxis(s, axis, 0)
            # For the energy bound, the nearer-neighbor difference gives
            # a centered derivative bounded in norm by the bond gradient.
            y = np.pad(x, ((2, 2), (0, 0), (0, 0)), mode="symmetric")
            d = np.sum(v*(y[3:-1]-y[1:-3]))
            far = np.sum(v*(y[4:]-y[:-4]))
            p2[axis] -= .5*h*h*d
            p4[axis] -= h*h*(8*d-far)/12
    return p2, p4


def motion(trial):
    f, old, h, dt = trial.f, trial.old, trial.h, trial.dt
    speed = old.copy()
    discard = np.zeros(3)
    trial.step(trial.n, h, dt, trial.gamma.ctypes.data, 1, f.ctypes.data,
               speed.ctypes.data, 4.5, discard.ctypes.data, 0)
    speed -= old
    speed /= 2*dt
    q = h**3*np.sum(f[2]*speed[3]-f[3]*speed[2])
    return q, *momentum(f, speed, h)


def predict(coord, f, center, q, energy, momentum2):
    """Compare with the compact radial family, allowing one constant phase."""
    r, u, v, omega = profiles.at_charge(q)
    interior = np.array([u[1:-1], v[1:-1]])
    rest = profiles.energy(r[1:-1], interior, omega)[0]
    velocity = momentum2/energy
    gamma = 1/np.sqrt(1-velocity@velocity)
    indices = [np.flatnonzero(abs(coord-a) <= 12) for a in center]
    region = np.ix_(*indices)
    x, y, z = np.ix_(*(coord[i]-a for i, a in zip(indices, center)))
    radius2 = x*x+y*y+z*z
    near = radius2 <= 144
    dot = (x*velocity[0]+y*velocity[1]+z*velocity[2])[near]
    boosted = np.sqrt(radius2[near]+(gamma*dot)**2)
    ufit = np.interp(boosted, r, u)
    vfit = np.interp(boosted, r, v)
    actual = (f[2][region]+1j*f[3][region])[near]
    first = (f[0][region]+1j*f[1][region])[near]
    norm = np.sum(abs(actual)**2)
    amp = np.sqrt(np.sum((abs(actual)-vfit)**2)/norm)
    uerr = np.sqrt(np.sum(abs(first-ufit)**2)/np.sum(abs(first-1)**2))

    def aligned_error(prediction):
        cross = np.sum(actual*np.conj(prediction))
        phase = cross/abs(cross)
        diff = np.sqrt(np.sum(abs(actual-phase*prediction)**2)/norm)
        return diff, abs(cross)/np.sqrt(norm*np.sum(abs(prediction)**2))

    error, overlap = aligned_error(vfit*np.exp(-1j*gamma*omega*dot))
    flat, _ = aligned_error(vfit)
    return omega, rest/q, v[0]**2, energy/(gamma*rest), amp, uerr, error, flat, overlap


def run(step, coupled, key):
    trial, _ = prepare(step, coupled, (*key, 14, "coupled"))
    end = 2040 if key[5] in (1, 5) else 1040
    if group(key) == "late":
        end = 8040 if key[:5] == BASE else 4040
    readings, fits = [], []
    for t in range(40, end+1, 20):
        if t > 40:
            trial.advance(20)
        measure = (t in (40, 100, 240, 440) or t % 200 == 40 or t >= end-200
                   or (group(key) == "late" and 840 <= t <= 1040))
        if measure:
            q, p2, p4 = motion(trial)
            power = trial.f[2]**2+trial.f[3]**2
            center = centroid(power, trial.coord)
            e = trial.measure()[0]
            m, m4 = [np.sqrt(e*e-p@p) for p in (p2, p4)]
            fits.append((*key, t, *predict(trial.coord, trial.f, center, q, e, p2)))
            assert abs(center).max()+12 < trial.inner
            del power
        row, _ = trial.sample(t, move=t < end)
        if measure:
            readings.append((*key, t, row[1], q, e, *p2, *p4, e/q, m/q, m4/q,
                             *row[11:14], row[16], row[20]))
            if t in (1040, 2040, 4040, 8040):
                print(f"{key} t={t} Q={q:.3f} E/Q={e/q:.5f} M/Q={m/q:.5f} "
                      f"field error={fits[-1][-3]:.4f}", flush=True)
    return readings, fits


def controls():
    rng = np.random.default_rng(18)
    for n in (3, 7, 11):
        h = .75
        a, b = rng.normal(size=(2, 4, n, n, n))
        p2, p4 = momentum(a, b, h)
        direct = []
        for ax in (1, 2, 3):
            x, v = np.moveaxis(a, ax, 0), np.moveaxis(b, ax, 0)
            direct.append(-.5*h**2*np.sum((x[1:]-x[:-1])*(v[1:]+v[:-1])))
        np.testing.assert_allclose(p2, direct)
        np.testing.assert_allclose(momentum(a, -b, h)[1], -p4)
        charge = np.sum(a[2]*b[3]-a[3]*b[2])*h**3
        free = .5*h**3*(np.sum(b*b)+np.sum(a[2:]**2))
        free += .5*h*sum(np.sum(np.diff(a, axis=i)**2) for i in (1, 2, 3))
        assert np.sqrt(charge**2+p2@p2) <= free


def main():
    controls()
    step, coupled = compile_sponge(block_sums=True), compile_solver()
    selection = os.environ.get("MOTION_GRIDS", "all")
    if selection not in ("all", "base", "fine", "late"):
        raise ValueError("MOTION_GRIDS must be all, base, fine or late")
    runs = [k for k in cases() if selection in ("all", group(k))]
    with (HERE/"motion.csv").open("w", newline="") as a, \
         (HERE/"profiles.csv").open("w", newline="") as b:
        writers = [csv.writer(f, lineterminator="\n") for f in (a, b)]
        for writer, columns in zip(writers, (MOTION, SHAPE)):
            writer.writerow((KEY+" "+columns).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for result in pool.map(lambda key: run(step, coupled, key), runs):
                for writer, file, rows in zip(writers, (a, b), result):
                    for row in rows:
                        write(writer, row)
                    file.flush()


if __name__ == "__main__":
    main()
