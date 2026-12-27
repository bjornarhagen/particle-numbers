"""Restart a straight core and release circular loops. Use python run.py 6."""
import csv
from io import StringIO
from pathlib import Path

import numpy as np

import core  # experiment 04, copied by the root runner

HERE = Path(__file__).resolve().parent


def force(f, h, g, rho=None, m=0):
    x, y, a, b = f
    d = 1 - x*x - y*y
    v2 = a*a + b*b
    out = core.laplacian(f, h)
    out[:2] += f[:2]*(d - g*v2)
    out[2:] += f[2:]*(g*d - 1 - 16*v2)
    if rho is None:
        # The original pinned u and reflecting v boundaries from 04.
        out[:2, [0, -1], :] = 0
        out[:2, :, [0, -1]] = 0
    else:
        # Cylindrical flux divergence, with reflecting outer faces.
        dr = np.diff(f, axis=1)/(2*h)
        out[:, 1:] += dr/rho[1:]
        out[:, :-1] += dr/rho[:-1]
        out[1, :, 0] -= 2*y[:, 0]/h**2  # only Im(u) is odd through z=0
        if m:
            out[2:] -= (m/rho)**2*f[2:]
    return out


def energy(f, velocity, h, g, rho=None, m=0):
    x, y, a, b = f
    v2 = a*a + b*b
    density = (.5*np.sum(velocity**2, axis=0) + (1-x*x-y*y-g*v2)**2/4
               + v2/2 + (16-g*g)*v2**2/4)
    dr2 = np.sum(np.diff(f, axis=1)**2, axis=0)
    dz2 = np.sum(np.diff(f, axis=2)**2, axis=0)
    if rho is None:
        return h*h*density.sum() + .5*(dr2.sum()+dz2.sum())
    # Integrate both halves. Radial bonds sit at cell faces. The odd component
    # jumps by 2*y at the midplane, with half the bond on each side.
    density += .5*(m/rho)**2*v2
    density[:, 0] += y[:, 0]**2/h**2
    bonds = np.sum((rho[:-1]+h/2)*dr2) + np.sum(rho*dz2)
    return 4*np.pi*(h*h*np.sum(rho*density) + .5*bonds)


def evolve(start, h, dt, g, gamma, kick, rate, end, rho=None, m=0):
    """A single initial impulse, followed by unforced centered time steps."""
    f = start
    speed = np.zeros_like(f)
    if kick == "spin":
        speed[3] = rate*f[2]
    elif kick in ("grow", "shrink"):
        speed[2] = (1 if kick == "grow" else -1)*rate*f[2]
    elif kick != "rest" or rate != 0:
        raise ValueError(kick)
    prev = f - dt*speed + .5*dt**2*(force(f, h, g, rho, m)-gamma*speed)
    a = gamma*dt/2
    weight = h*h if rho is None else 4*np.pi*rho*h*h
    q0 = np.sum(weight*f[2]*speed[3])
    for step in range(round(end/dt)+1):
        nxt = (2*f - (1-a)*prev + dt**2*force(f, h, g, rho, m))/(1+a)
        velocity = (nxt-prev)/(2*dt)
        q = weight*(f[2]*velocity[3]-f[3]*velocity[2])
        expected = q0*((1-a)/(1+a))**step
        if not abs(q.sum()-expected) < 1e-10*max(1, abs(q0)):
            raise ArithmeticError("Internal rotation balance failed")
        yield round(step*dt, 6), f, velocity, q
        prev, f = f, nxt


def straight(writer, h, width, ratio, checks_only=False):
    # Reuse the relaxed solution, reset velocities, and free both v components.
    relaxed = core.run(csv.writer(StringIO()), "vortex", 4, h, half_width=width)
    start = np.concatenate([relaxed, np.zeros_like(relaxed[:1])])
    mid = round(width/h)
    x = np.arange(-mid, mid+1)*h
    near = x[:, None]**2 + x**2 <= 3**2
    tests = [(4, 0, .6), (0, 0, .6)]
    if not checks_only:
        tests += [(4, .1, .6), (4, 0, 1.2), (4, 0, 0), (4, 0, -.6)]
    dt = ratio*h
    for g, gamma, rate in tests:
        kick = "spin" if rate else "rest"
        phase = 0.
        last = complex(start[2, mid, mid])
        for step, (t, f, speed, q) in enumerate(evolve(start, h, dt, g, gamma, kick, rate, 16)):
            z = complex(*f[2:, mid, mid])
            delta = np.angle(z*last.conjugate())
            if abs(z) < 1e-6 or abs(delta) >= np.pi/2:
                raise ValueError("Unresolved rotation at the center")
            phase += delta
            last = z
            if step % round(.2/dt) == 0:
                metrics = [q.sum(), q[near].sum(), abs(z), phase/(2*np.pi), energy(f, speed, h, g)]
                writer.writerow([h, width, dt, g, gamma, rate, t, core.winding(f[:2], h),
                                 *[f"{v:.12g}" for v in metrics]])


def ring_state(h, m, width, radius=6.):
    """Circular vortex viewed in a meridian, with even/odd images at the axis."""
    coord = (np.arange(round(width/h))+.5)*h
    rho, z = coord[:, None], coord[None, :]
    d1 = (rho-radius)**2 + z*z
    d2 = (rho+radius)**2 + z*z
    u = (rho*rho + z*z - radius**2 + 2j*radius*z)/np.sqrt((d1+2)*(d2+2))
    v = .387*(np.exp(-d1/5) + (-1)**m*np.exp(-d2/5))
    return np.array([u.real, u.imag, v, np.zeros_like(v)]), rho, z


def rings(u, rho):
    """Count winding plaquettes in the upper half and across the symmetry plane."""
    phi = np.arctan2(u[1], u[0])/(2*np.pi)
    r = np.rint(np.diff(phi, axis=0))
    z = np.rint(np.diff(phi, axis=1))
    off = np.diff(r, axis=1) - np.diff(z, axis=0)
    # Complex conjugation relates the rows just above and below the plane.
    across = np.diff(np.rint(2*phi[:, 0])) - 2*r[:, 0]
    ids = np.flatnonzero(across)
    total = len(ids) + 2*np.count_nonzero(off)
    if len(ids) != 1 or total != 1:
        return total, None
    j = ids[0]
    x = u[0, :, 0]
    if x[j]*x[j+1] > 0:
        raise ValueError("Winding and zero interpolation disagree")
    radius = rho[j,0] + (rho[j+1,0]-rho[j,0])*x[j]/(x[j]-x[j+1])
    return total, radius


def release(writer, h, ratio, width=20, checks_only=False):
    dt = ratio*h
    for m in (0, 1):
        start, rho, z = ring_state(h, m, width)
        for gamma in (0, .1):
            tests = [("rest", 0), ("spin", .6)]
            if not checks_only:
                tests += [("grow", .6), ("shrink", .6), ("spin", 1.2)]
            for kick, rate in tests:
                states = evolve(start, h, dt, 4, gamma, kick, rate, 12, rho, m)
                for t, f, speed, q in states:
                    count, radius = rings(f[:2], rho)
                    near = ""
                    if radius is not None:
                        mask = (rho-radius)**2 + z*z <= 3**2
                        near = f"{q[mask].sum():.12g}"
                    writer.writerow([h, width, dt, m, gamma, kick, rate, t, count,
                                     "" if radius is None else f"{radius:.9g}",
                                     f"{q.sum():.12g}", near, f"{energy(f,speed,h,4,rho,m):.12g}"])


def size_check(writer, h):
    """Additional undamped, one-turn runs. Stop at the first empty frame."""
    dt = .4*h
    for radius in (4, 6, 8, 10, 12):
        start, rho, _ = ring_state(h, 1, 32, radius)
        for kick, rate in (("rest", 0), ("spin", .3), ("spin", .6), ("spin", 1.2),
                           ("grow", .6), ("shrink", .6)):
            states = evolve(start, h, dt, 4, 0, kick, rate, 18, rho, 1)
            for t, f, _, _ in states:
                count, _ = rings(f[:2], rho)
                if count == 0:
                    writer.writerow([radius, h, dt, kick, rate, round(t-dt, 6), t])
                    break
            else:
                raise RuntimeError("No empty frame in size check")


def controls():
    """Check the detector and the cylindrical force against the energy gradient."""
    h = .25
    rng = np.random.default_rng(1964)
    for m in (0, 1):
        f, rho, _ = ring_state(h, m, 8)
        count, radius = rings(f[:2], rho)
        assert count == 1 and abs(radius-6) < .002
        flat = np.zeros_like(f[:2])
        flat[0] = 1
        assert rings(flat, rho) == (0, None)
        f += .05*rng.normal(size=f.shape)
        direction = rng.normal(size=f.shape)
        eps = 1e-6
        energies = [energy(f+sign*eps*direction, np.zeros_like(f), h, 4, rho, m)
                    for sign in (-1, 1)]
        slope = -np.sum(4*np.pi*rho*h*h*direction*force(f, h, 4, rho, m))
        np.testing.assert_allclose((energies[1]-energies[0])/(2*eps), slope, rtol=1e-7)


def main():
    controls()
    with (HERE/"straight.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("h half_width dt g damping rate time u_turns q_total q_near center_v turns_time energy".split())
        for h in (.25, .125):
            straight(writer, h, 12, .4)
        straight(writer, .25, 12, .2, checks_only=True)
        straight(writer, .25, 24, .4, checks_only=True)
    print("Straight core and release controls completed.", flush=True)
    with (HERE/"rings.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("h width dt m damping kick rate time count radius q_total q_near energy".split())
        for h in (.25, .125):
            release(writer, h, .4)
        release(writer, .25, .2, checks_only=True)
        release(writer, .25, .4, width=28, checks_only=True)
    print("Free ring comparisons completed.", flush=True)
    with (HERE/"sizes.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("radius h dt kick rate last_present first_empty".split())
        for h in (.25, .125):
            size_check(writer, h)


if __name__ == "__main__":
    main()
