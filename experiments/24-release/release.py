"""Radial and lopsided phase impulses on a compact Cartesian state."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
from math import ceil, sqrt
import os
import subprocess

import numpy as np

from cube import Cube, GRIDS, DELTAS, HERE


KEY = "h width dt delta multiple uneven"
FIELDS = ("q_start energy critical scale rate q12_fold scale12 normalization "
          "entry exit center_exit charge_exit last max_error max_odd drift")
TRACK = "time tau q q12 center odd distance y z"


class Solver:
    def __init__(self):
        lib = HERE/"evolve.so"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                        "-shared", "-fPIC", str(HERE/"evolve.cpp"), "-o", str(lib)], check=True)
        dll = C.CDLL(str(lib))
        self.evolve, self.observe = dll.evolve, dll.observe
        i, d, p = C.c_int, C.c_double, C.c_void_p
        self.evolve.argtypes = [i, d, d, i, p, p]
        self.observe.argtypes = [i, d, d, p, p, p]
        self.evolve.restype = self.observe.restype = None

    def advance(self, cur, old, h, dt, steps):
        self.evolve(cur.shape[1], h, dt, steps, cur.ctypes.data, old.ctypes.data)
        return (old, cur) if steps % 2 else (cur, old)

    def sample(self, cur, old, h, dt):
        result = np.empty(5)
        self.observe(cur.shape[1], h, dt, cur.ctypes.data, old.ctypes.data, result.ctypes.data)
        return result


def controls(solver):
    rng = np.random.default_rng(24)
    for n in (5, 11):
        h, dt = 1.3, .4
        cur = np.zeros((3, n, n, n))
        cur[0] = 1
        old = cur.copy()
        for layer in (cur, old):
            layer[:, 1:-1, 1:-1, 1:-1] += .01*rng.normal(size=(3, n-2, n-2, n-2))
        a, b = cur.copy(), old.copy()
        for _ in range(5):
            u, x, y = a
            d, power = 1-u*u, x*x+y*y
            g = 4.5*d-1-16*power
            lap = sum(np.roll(a, 1, axis=k)+np.roll(a, -1, axis=k)-2*a for k in (1, 2, 3))/h**2
            nxt = 2*a-b+dt*dt*(lap+a*np.array([d-4.5*power, g, g]))
            b[:, 1:-1, 1:-1, 1:-1] = nxt[:, 1:-1, 1:-1, 1:-1]
            a, b = b, a
        cur, old = solver.advance(cur, old, h, dt, 5)
        np.testing.assert_allclose(cur, a, atol=1e-13)
        np.testing.assert_allclose(old, b, atol=1e-13)
        q = h**3*np.sum(b[1]*a[2]-b[2]*a[1])/dt
        np.testing.assert_allclose(solver.sample(cur, old, h, dt)[0], q, atol=1e-13)


def norm2(v, field):
    """Leading phase cost, apart from h/2."""
    s = 0.
    for axis in range(3):
        a, f = np.moveaxis(v, axis, 0), np.moveaxis(field, axis, 0)
        s += np.sum(a[:-1]*a[1:]*np.diff(f, axis=0)**2)
    return s


def prepare(cube, minimum, delta):
    h, width, dt = cube.grid
    w, f, df, curvature = minimum
    _, _, scale, rate, critical = cube.coefficients(minimum)
    omega = w*sqrt(1-(w*dt/2)**2)
    slope = (1-(w*dt)**2/2)*w/omega
    mask = cube.r2 <= 144
    q12 = omega*cube.dot(f[1], f[1]*mask)
    derivative = cube.dot(f[1]*mask, slope*f[1]+2*omega*df[1])
    scale12 = -derivative*sqrt(2*delta/curvature)
    t, state = cube.at_offset(minimum, delta)
    n = cube.n
    axis = np.arange(-n, n+1)
    idx = abs(axis[1:-1])
    u, v = (a[np.ix_(idx, idx, idx)] for a in state)
    u, v = np.pad(u, 1, constant_values=1), np.pad(v, 1)
    x, y, z = np.ix_(*(h*axis for _ in range(3)))
    r2 = x*x+y*y+z*z
    radial = r2/(100+r2)
    angular = (x*x-z*z+x*y-2*y*z+.8*z*x+2*x*y*z/np.sqrt(100+r2))/(100+r2)
    normalization = sqrt(norm2(v, radial)/norm2(v, angular))
    angular *= normalization
    assert abs(norm2(v, radial+angular)/norm2(v, radial)-2) < 1e-10
    return (u, v, t*sqrt(1-(t*dt/2)**2), radial, angular, f[1, 0, 0, 0],
            critical*delta**.75, scale*sqrt(delta), rate*delta**.25, q12, scale12,
            normalization, cube.charge(f, w)+delta)


def launch(solver, h, dt, u, v, omega, phase):
    cur = np.array([u, v*np.cos(phase), v*np.sin(phase)])
    old = cur.copy()
    # Average the state and the zero-difference update to initialize acceleration.
    solver.advance(cur, old, h, dt, 1)
    old += cur
    old *= .5
    old[1] += dt*omega*cur[2]
    old[2] -= dt*omega*cur[1]
    potential = .25*(1-u*u-4.5*v*v)**2+.25*(16-4.5**2)*v**4+.5*(1+omega**2)*v*v
    energy = h**3*np.sum(potential)+h/2*sum(np.sum(np.diff(cur, axis=k)**2) for k in (1, 2, 3))
    return cur, old, energy


def trial(solver, grid, delta, prepared, multiple, uneven, *, phase=None):
    h, width, dt = grid
    key = (*grid, delta, multiple, uneven)
    u, v, omega, radial, angular, center, critical, scale, rate, q12, scale12, norm, target = prepared
    if phase is None:
        phase = multiple*critical*(radial+uneven*angular)
    cur, old, energy = launch(solver, h, dt, u, v, omega, phase)
    stride = max(1, round(.02/(rate*dt)))
    limit = ceil((18 if multiple else 6)/(stride*dt*rate))
    largest = odd_max = drift = 0.
    first = stop = None
    entered, exits = [False, False], [0, 0]
    rows = []
    for j in range(limit+1):
        time = j*stride*dt
        if j:
            cur, old = solver.advance(cur, old, h, dt, stride)
        obs = solver.sample(cur, old, h, dt)
        total, inside, value, odd, distance = obs
        assert np.isfinite(obs).all()
        if not j:
            start = total
            assert abs(start-target) < 1e-8
        largest = max(largest, abs(total-target))
        odd_max, drift = max(odd_max, odd), max(drift, distance)
        y, z = (center-value)/scale, (q12-inside)/scale12
        event = False
        for k, signal in enumerate((y, z)):
            if not entered[k] and signal >= -.35:
                event = entered[k] = True
            if entered[k] and not exits[k] and (signal > 2 or signal < -.75):
                exits[k] = 1 if signal > 2 else -1
                event = True
        if entered[0] and first is None:
            first = time
        if exits[0] and stop is None:
            stop = time
        if j % 5 == 0 or event or j == limit:
            rows.append((*key, time, time*rate, *obs, y, z))
        if all(exits):
            break
    print(key, "outcome", exits, "tau", round(time*rate, 3), "drift", round(drift, 4),
          "odd", round(odd_max, 6), flush=True)
    return (*key, start, energy, critical, scale, rate, q12, scale12, norm,
            first, stop, *exits, time, largest, odd_max, drift), rows


def cases():
    for grid in GRIDS:
        cube = Cube(grid)
        minimum = cube.minimum()
        for delta in DELTAS:
            prepared = prepare(cube, minimum, delta)
            yield grid, delta, prepared, 0, 0
            for uneven in (0, 1):
                for a in (.95, 1.05, .99, 1.01):
                    for sign in (-1, 1):
                        yield grid, delta, prepared, sign*a, uneven


def main():
    solver = Solver()
    controls(solver)
    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"tracks.csv").open("w", newline="") as b:
        summary, tracks = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        summary.writerow((KEY+" "+FIELDS).split())
        tracks.writerow((KEY+" "+TRACK).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, samples in pool.map(lambda args: trial(solver, *args), cases()):
                summary.writerow([None if x is None else f"{x:.14g}" for x in row])
                for sample in samples:
                    tracks.writerow([f"{x:.13g}" for x in sample])
                a.flush()
                b.flush()


if __name__ == "__main__":
    main()
