"""Release the prepared patterns into the Cartesian wave solver from 05."""
from concurrent.futures import ThreadPoolExecutor
import ctypes as C
import os
import subprocess

import numpy as np

from binding import HERE, GRIDS, CHARGES, save

G = 4.5


def compile_solver():
    lib = HERE/"coupled.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(HERE/"coupled.cpp"), "-o", str(lib)], check=True)
    step = C.CDLL(str(lib)).coupled
    i, d, p = C.c_int, C.c_double, C.c_void_p
    step.argtypes = [i, d, d, d, i, p, p, d]
    step.restype = None
    return step


def cartesian(h, width, charge, epsilon):
    u, v = np.load(HERE/f"profile-{h}-{width}-{charge}.npy")
    n = 2*len(u)
    coord = (np.arange(n)+.5-n/2)*h
    xy = coord[:, None] + 1j*coord
    rho = abs(xy)
    phase = xy/rho
    # z layers already match. Interpolate radially and taper the last 3 units.
    index = rho/h - .5
    j = np.minimum(index.astype(int), len(u)-2)
    t = np.minimum(index-j, 1.)[..., None]
    def lift(a):
        half = (1-t)*a[j] + t*a[j+1]
        return np.concatenate((half[..., ::-1], half), axis=-1)
    radius = np.hypot(rho[..., None], coord)
    taper = .5-.5*np.cos(np.pi*np.clip((width-radius)/3, 0, 1))
    f = np.zeros((4, n, n, n))
    f[0] = 1 + (lift(u)-1)*taper
    modulation = (xy**2).real/(1+rho**2)
    v3 = lift(v)*taper*(phase*(1+epsilon*modulation))[..., None]
    f[2], f[3] = v3.real, v3.imag
    return f, phase**2, radius <= 12


def energy(f, speed, h):
    v2 = f[2]**2+f[3]**2
    deficit = 1-f[0]**2-f[1]**2
    potential = (deficit-G*v2)**2/4 + v2/2 + (16-G*G)*v2**2/4
    bonds = sum(np.sum(np.diff(f, axis=k)**2) for k in (1, 2, 3))
    return h**3*(potential.sum() + .5*np.sum(speed**2)) + .5*h*bonds


def pieces(power, level):
    """Count face-connected components of a 3D level set, without wrapping."""
    cells = np.pad(power >= level, 1)
    n = len(cells)
    todo = set(np.flatnonzero(cells).tolist())
    count = 0
    offsets = (1, -1, n, -n, n*n, -n*n)
    while todo:
        count += 1
        stack = [todo.pop()]
        while stack:
            i = stack.pop()
            for d in offsets:
                j = i+d
                if j in todo:
                    todo.remove(j)
                    stack.append(j)
    return count


def winding(v, h):
    """Interpolate on the circle of radius 5 in the midplane."""
    mid = v.shape[1]//2
    xy = 5*np.exp(2j*np.pi*np.arange(128)/128)/h + (1+1j)*(mid-.5)
    i, j = xy.real.astype(int), xy.imag.astype(int)
    x, y = xy.real-i, xy.imag-j
    plane = (v[0, :, :, mid-1:mid+1].mean(axis=-1)
             + 1j*v[1, :, :, mid-1:mid+1].mean(axis=-1))
    path = ((1-x)*((1-y)*plane[i, j]+y*plane[i, j+1])
            + x*((1-y)*plane[i+1, j]+y*plane[i+1, j+1]))
    minimum = abs(path).min()
    turns = []
    for p in (path, path[::2]):
        steps = np.angle(np.roll(p, -1)*p.conj())
        if minimum < .01 or abs(steps).max() >= np.pi/2:
            return minimum, None
        turns.append(round(steps.sum()/(2*np.pi)))
    return minimum, turns[0] if turns[0] == turns[1] else None


def trial(step, params):
    h, width, charge, epsilon, ratio = params
    f, angle2, inside = cartesian(h, width, charge, epsilon)
    n, dt = len(inside), ratio*h

    def advance(cur, old, steps):
        step(n, h, dt, 0., steps, cur.ctypes.data, old.ctypes.data, G)
        return (old, cur) if steps % 2 else (cur, old)

    # One centered Taylor start with v_t = i omega v at the specified Q.
    omega = charge/(h**3*np.sum(f[2:]**2))
    old = f.copy()
    advance(f, old, 1)
    old += f
    old *= .5
    old[2] += dt*omega*f[3]
    old[3] -= dt*omega*f[2]
    rows, slices = [], []
    stride = round(3/dt)
    assert abs(stride*dt-3) < 1e-10
    for time in range(0, 241, 3):
        if time:
            f, old = advance(f, old, stride)
        # This two-layer charge sums to the conserved centered charge.
        q = (old[2]*f[3]-old[3]*f[2])*(h**3/dt)
        if not abs(q.sum()-charge) < 1e-9*charge:
            raise ArithmeticError((params, time, q.sum()))
        power = f[2]**2 + f[3]**2
        column = power.sum(axis=2)
        moment = (column*angle2).sum()/column.sum()
        e = None
        if time % 60 == 0:
            nxt = old.copy()
            advance(f, nxt, 1)
            e = energy(f, (nxt-old)/(2*dt), h)
        peak = power.max()
        rows.append((*params, time, omega, q.sum(), q[inside].sum()/charge,
                     peak, moment.real, moment.imag, abs(moment), e,
                     pieces(power, peak/2), pieces(power, peak/4), *winding(f[2:], h)))
        if (h, width, epsilon, ratio) == (.375, 24, .05, .4):
            slices.append(power[:, :, n//2].copy())
    if slices:
        np.savez_compressed(HERE/f"midplane-{charge}.npz", power=slices)
    print(f"3D release {params} completed.", flush=True)
    return rows


def releases(step):
    cases = [(h, width, q, .05, .4) for h, width in GRIDS[:3] for q in CHARGES]
    cases += [(.5, 24, q, eps, ratio) for q in CHARGES
              for eps, ratio in ((0, .4), (.025, .4), (.05, .2))]
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "3"))) as pool:
        for rows in pool.map(lambda case: trial(step, case), cases):
            yield from rows


if __name__ == "__main__":
    diagonal = np.eye(3)[:, :, None]*np.ones(3)
    assert pieces(diagonal, .5) == 3
    assert pieces(np.ones_like(diagonal), .5) == 1
    save("release.csv", "h width charge epsilon dt_over_h time initial_rate q_total "
         "inside12 peak_power cos2 sin2 asymmetry energy pieces50 pieces25 min_circle_v turns",
         releases(compile_solver()))
