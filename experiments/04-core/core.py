"""Can a uniform seed grow on a straight, imposed vortex? Run with python run.py 4."""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GAMMA = .4
SEED = .001


def laplacian(f, h):
    """Four neighbours, with each missing neighbour replaced by the edge value."""
    out = np.zeros_like(f)
    for axis in (-1, -2):
        d = np.diff(f, axis=axis)
        view = np.moveaxis(out, axis, -1)
        delta = np.moveaxis(d, axis, -1)
        view[..., :-1] += delta
        view[..., 1:] -= delta
    return out / h**2


def force(field, g, h):
    # v starts on a single internal axis. Its other component stays exactly zero.
    x, y, v = field
    deficit = 1 - x*x - y*y
    out = laplacian(field, h)
    out[:2] += field[:2] * (deficit - g*v*v)
    out[2] += v * (g*deficit - 1 - 16*v*v)
    out[:2, [0, -1], :] = 0
    out[:2, :, [0, -1]] = 0
    return out


def energy(field, velocity, g, h):
    x, y, v = field
    potential = (1-x*x-y*y-g*v*v)**2/4 + v*v/2 + (16-g*g)*v**4/4
    bonds = sum(np.sum(np.diff(field, axis=i)**2) for i in (1, 2))
    return .5*bonds + h**2*(potential.sum() + .5*np.sum(velocity**2))


def winding(u, h):
    """Count turns on a counterclockwise square with half-width 3."""
    m = u.shape[1]//2
    a, b = m-round(3/h), m+round(3/h)
    z = u[0] + 1j*u[1]
    path = np.r_[z[a,a:b], z[a:b,b], z[b,b:a:-1], z[b:a:-1,a]]
    angle = np.angle(np.roll(path, -1)*path.conj())
    if abs(path).min() < .1 or abs(angle).max() >= np.pi/2:
        raise ValueError("Unresolved transverse winding")
    return round(angle.sum()/(2*np.pi))


def run(writer, case, g, h, half_width=12, step_ratio=.4):
    dt = step_ratio*h
    m = round(half_width/h)
    x, y = np.meshgrid(np.arange(-m, m+1)*h, np.arange(-m, m+1)*h)
    r = np.hypot(x, y)
    v = np.full_like(r, SEED)
    if case == "uniform":
        field = np.array([np.ones_like(r), np.zeros_like(r), v])
    else:
        field = np.array([x/np.sqrt(r*r+2), y/np.sqrt(r*r+2), v])

    # Taylor start from rest, then centered damped steps. Save centered velocities.
    prev = field + .5*dt**2*force(field, g, h)
    a = GAMMA*dt/2
    for step in range(round(80/dt)+1):
        nxt = (2*field - (1-a)*prev + dt**2*force(field, g, h))/(1+a)
        if step % round(2/dt) == 0:
            v = field[2]
            speed = (nxt-prev)/(2*dt)
            metrics = [abs(v[m,m]), np.sqrt(np.mean(v[r<=2]**2)),
                       np.sqrt(np.mean(v[(r>=6)&(r<=9)]**2)), energy(field, speed, g, h)]
            if not np.isfinite(metrics).all():
                raise FloatingPointError((case, g, h, step))
            writer.writerow([case, g, h, half_width, dt, round(step*dt),
                             winding(field[:2], h), *[f"{x:.10g}" for x in metrics]])
        if step == round(80/dt):
            return field
        prev, field = field, nxt


def mode_bounds(u, h, g):
    """Bound the largest eigenvalue of the linear v force on the frozen vortex."""
    local = g*(1 - np.sum(u*u, axis=0)) - 1
    w = np.ones_like(local)
    for i in range(5000):
        lw = laplacian(w, h) + local*w
        if i % 50 == 0:
            ratio = lw/w
            if np.ptp(ratio) < .001:
                return ratio.min(), ratio.max()
        # The shifted matrix is nonnegative. Normalize without changing the ratios.
        w += .2*h*h*lw
        w /= w.max()
    raise ArithmeticError("Mode bounds did not converge")


def main():
    with (HERE/"core.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("case g h half_width dt time u_turns center_v inner_rms outer_rms energy".split())
        for h in (.5, .25, .125):
            baseline = run(writer, "vortex", 0, h)
            if h == .25:
                with (HERE/"modes.csv").open("w", newline="") as modes:
                    bounds = csv.writer(modes, lineterminator="\n")
                    bounds.writerow(["g", "h", "lower", "upper"])
                    for g in (2, 4):
                        lo, hi = mode_bounds(baseline[:2], h, g)
                        bounds.writerow([g, h, f"{lo:.10g}", f"{hi:.10g}"])
            run(writer, "vortex", 2, h)
            run(writer, "vortex", 4, h)
            run(writer, "uniform", 4, h)
            print("Completed grid spacing", h, flush=True)
        run(writer, "vortex", 4, .25, step_ratio=.2)
        run(writer, "vortex", 4, .25, half_width=18)


if __name__ == "__main__":
    main()
