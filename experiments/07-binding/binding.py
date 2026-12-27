"""Compare free loops and search for steady rotating profiles. Run python run.py 7."""
import csv
from pathlib import Path

import numpy as np

import rotation as ring  # experiment 06, staged by the root runner

HERE = Path(__file__).resolve().parent
GRIDS = ((.5, 24), (.375, 24), (.5, 32), (.25, 32))
CHARGES = (300, 500)


def loops():
    for h in (.25, .125):
        dt = .4*h
        for radius in (6, 10):
            start, rho, z = ring.ring_state(h, 1, 32, radius)
            for g in (4, 4.5):
                for rate in (0, .6, .8):
                    kick = "spin" if rate else "rest"
                    states = ring.evolve(start, h, dt, g, 0, kick, rate, 18, rho, 1)
                    first = again = near = None
                    for t, f, speed, q in states:
                        count, r = ring.rings(f[:2], rho)
                        if t == 0:
                            q0 = q.sum()
                            e0 = ring.energy(f, speed, h, g, rho, 1)
                        if t == 5 and rate and r is not None:
                            near = q[(rho-r)**2 + z*z <= 9].sum()/q0
                        if count == 0 and first is None:
                            first = t
                        if count and first is not None:
                            again = t
                            break
                    yield h, dt, radius, g, rate, q0, e0, near, first, again


def seed(h, width, charge, vortex):
    f, rho, z = ring.ring_state(h, 1, width, 6)
    # A tube with a smooth wall and opposite image to make V vanish on axis.
    a = np.sqrt(charge/(.85*.25*2*np.pi**2*6))
    f[2] = .25*(np.tanh((a-np.hypot(rho-6, z))/1.5)
                - np.tanh((a-np.hypot(rho+6, z))/1.5))
    if not vortex:
        f[0] = np.hypot(f[0], f[1])
        f[1] = 0
    assert ring.rings(f[:2], rho)[0] == int(vortex)
    return f, rho, z


def descent(f, h, rho, g, charge):
    # Minus the volume-weighted gradient of E_Q. V is real in the rotating frame.
    omega = charge/np.sum(4*np.pi*rho*h*h*f[2]**2)
    force = ring.force(f, h, g, rho, 1)
    force[2] += omega**2*f[2]
    return omega, force


def objective(f, h, rho, g, charge):
    inertia = np.sum(4*np.pi*rho*h*h*f[2]**2)
    return ring.energy(f, np.zeros_like(f), h, g, rho, 1) + .5*charge**2/inertia


def gradient_check():
    h, g, charge = .5, 4.5, 300
    f, rho, _ = seed(h, 12, charge, True)
    d = np.random.default_rng(7).normal(size=f.shape)
    d[3] = 0
    _, force = descent(f, h, rho, g, charge)
    slope = -np.sum(4*np.pi*rho*h*h*d*force)
    eps = 1e-6
    left, right = [objective(f+s*eps*d, h, rho, g, charge) for s in (-1, 1)]
    np.testing.assert_allclose((right-left)/(2*eps), slope, rtol=1e-7)


def relax(h, width, g, charge, vortex):
    f, rho, z = seed(h, width, charge, vortex)
    dt = .4*h
    b = (2.8/width)*dt/2
    previous = f
    # This damped iteration is a search in profile space, not elapsed model time.
    for _ in range(round(14*width/dt)):
        _, force = descent(f, h, rho, g, charge)
        previous, f = f, (2*f - (1-b)*previous + dt**2*force)/(1+b)
    omega, force = descent(f, h, rho, g, charge)
    residual = abs(force).max()
    if not residual < 1e-7:
        raise ArithmeticError((h, width, g, charge, vortex, residual))
    e = objective(f, h, rho, g, charge)
    q = 4*np.pi*rho*h*h*omega*f[2]**2
    inside = q[rho**2+z**2 <= 12**2].sum()/charge
    count = ring.rings(f[:2], rho)[0]
    edge = max(abs(f[2, -1]).max(), abs(f[2, :, -1]).max())
    metrics = (omega, e/charge, inside, count, np.hypot(*f[:2]).min(),
               abs(f[2]).max(), edge, residual)
    return f, metrics


def profiles():
    for h, width in GRIDS:
        tests = [(4.5, q, False) for q in CHARGES]
        if width == 32:
            tests += [(4.5, q, True) for q in CHARGES]
        if h == .5:
            tests.append((4, 500, False))
        for g, q, vortex in tests:
            f, metrics = relax(h, width, g, q, vortex)
            if not vortex and g == 4.5:
                np.save(HERE/f"profile-{h}-{width}-{q}.npy", f[[0, 2]])
            yield h, width, g, q, int(vortex), *metrics


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow(["" if x is None else f"{x:.12g}" for x in row])
            file.flush()


if __name__ == "__main__":
    gradient_check()
    save("profiles.csv", "h width g charge initial_rings omega e_over_q inside12 rings "
         "min_u peak_v edge_v residual", profiles())
    print("Fixed-charge searches completed.", flush=True)
    save("loops.csv", "h dt radius g rate charge energy near5 first_empty next_present", loops())
    print("Free loop comparisons completed.", flush=True)
