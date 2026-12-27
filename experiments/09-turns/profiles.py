"""Prepare equal-charge rotating profiles for experiment 09."""
import numpy as np

import rotation as ring
from binding import HERE, save

G = 4.5
Q = 1000


def peak_radius(v, h):
    """Fit a parabola to the three midplane samples around the radial peak."""
    line = abs(v[:, 0])
    j = int(line.argmax())
    if not 0 < j < len(line)-1:
        raise ValueError("Peak at the axis or outer wall")
    left, peak, right = line[j-1:j+2]
    offset = .5*(right-left)/(2*peak-left-right)
    return float(h*(j+.5+offset))


def relax(h, width, m):
    # Start without a u vortex. The image pair and taper give v ~ rho**m.
    radius = max(6, 3*m)
    f, rho, z = ring.ring_state(h, m, width, radius)
    f[0] = np.hypot(*f[:2])
    f[1] = 0
    a = np.sqrt(Q/(.85*.25*2*np.pi**2*radius))
    f[2] = .25*(np.tanh((a-np.hypot(rho-radius, z))/1.5)
                - np.tanh((a-np.hypot(rho+radius, z))/1.5))*np.tanh(rho/2)**(m-1)

    # The m²/rho² contribution grows near the axis. Reduce the step for high m.
    dt = h*min(.4, .82/m)
    b = (2.8/width)*dt/2
    weight = 4*np.pi*rho*h*h
    previous = f
    steps = round(14*width/dt)
    for i in range(steps+1):
        omega = Q/np.sum(weight*f[2]**2)
        force = ring.force(f, h, G, rho, m)
        force[2] += omega**2*f[2]
        if i < steps:
            previous, f = f, (2*f - (1-b)*previous + dt**2*force)/(1+b)

    residual = abs(force).max()
    if not residual < 1e-7:
        raise ArithmeticError((h, width, m, residual))
    u, v = f[0], f[2]
    energy = ring.energy(f, np.zeros_like(f), h, G, rho, m) + .5*Q*omega
    edge = max(abs(v[-1]).max(), abs(v[:, -1]).max())
    row = (h, width, G, Q, m, omega, energy/Q, peak_radius(v, h),
           abs(u).min(), abs(v).max(), edge, residual)
    return u, v, row


def prepare():
    rows = []
    for h, width in ((.625, 40), (.5, 40), (.5, 48)):
        for m in range(1, 5):
            u, v, row = relax(h, width, m)
            rows.append(row)
            if width == 40:
                np.save(HERE/f"shape-{h}-{m}.npy", [u, v])
    save("shapes.csv", "h width g charge m omega e_over_q r_peak min_u peak_v edge_v residual",
         rows)


def load(h, m):
    u, v = np.load(HERE/f"shape-{h}-{m}.npy")
    return u, v, peak_radius(v, h)
