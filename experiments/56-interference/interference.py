"""Release two opposite phase pulses and compare with free propagation."""
import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
KEY = "h dt kind amplitude time"
HISTORY = ("displacement speed field_error velocity_error radial "
           "kinetic gradient potential")
PROFILE = "x re im velocity_re velocity_im"


def shape(x):
    """A compact pulse and its spatial derivative."""
    angle = (np.pi/12)*np.clip(x, -6, 6)
    c = np.where(abs(x) < 6, np.cos(angle), 0.)
    return c**8, -(2*np.pi/3)*c**7*np.sin(angle)


def reference(x, t, kind, amplitude):
    left, dl = shape(x+12-t)
    right, dr = shape(x-12+t) if kind != "single" else (0., 0.)
    theta = amplitude*(left-right)
    omega = -amplitude*(dl+dr)
    if kind == "linear":
        return 1+1j*theta, 1j*omega
    u = np.exp(1j*theta)
    return u, 1j*omega*u


def evolve(h, kind, amplitude, history, summary):
    dt = h/2
    x = np.arange(-round(72/h), round(72/h)+1)*h
    shared = slice(round(52/h), round(92/h)+1, round(.125/h))
    u, velocity = reference(x, 0, kind, amplitude)
    linear = kind == "linear"
    force = np.zeros_like(u)

    def accelerate():
        force[1:-1] = (u[:-2]-2*u[1:-1]+u[2:])/(h*h)
        if not linear:
            force[:] += (1-u.real**2-u.imag**2)*u

    def square(v):
        return h*np.sum(abs(v)**2)

    def norm(v):
        return np.sqrt(square(v))

    accelerate()
    for step in range(round(24/dt)+1):
        if step:
            # Velocity Verlet keeps the field and its velocity at the same time.
            velocity += (.5*dt)*force
            u += dt*velocity
            accelerate()
            velocity += (.5*dt)*force
        if step % round(.5/dt):
            continue
        t = step*dt
        key = h, dt, kind, amplitude, t
        ref, speed = reference(x, t, kind, amplitude)
        kinetic = .5*square(velocity)
        gradient = .5*square(np.diff(u)/h)
        potential = 0. if linear else .25*square(1-abs(u)**2)
        history.writerow((*key, norm(u-1), norm(velocity), norm(u-ref),
                          norm(velocity-speed), norm(abs(u)-1), kinetic, gradient, potential))
        if t in (12, 24):
            for xx, a, b in zip(x[shared], u[shared], velocity[shared], strict=True):
                summary.writerow((*key, xx, a.real, a.imag, b.real, b.imag))


def main():
    with (HERE/"history.csv").open("w", newline="") as a, \
         (HERE/"summary.csv").open("w", newline="") as b:
        history, summary = (csv.writer(f, lineterminator="\n") for f in (a, b))
        history.writerow((KEY+" "+HISTORY).split())
        summary.writerow((KEY+" "+PROFILE).split())
        for h in (1/8, 1/16, 1/32, 1/64):
            evolve(h, "linear", 1., history, summary)
            evolve(h, "single", .8, history, summary)
            for amp in (.025, .05, .10, .20, .40, .80):
                evolve(h, "pair", amp, history, summary)
            print("Completed spacing", h, flush=True)


if __name__ == "__main__":
    main()
