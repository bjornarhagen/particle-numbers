"""Follow matched clouds well past their first excursion in an absorbing cube."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
from math import sqrt
import os
import subprocess

import numpy as np

import cube
import release
import shape


HERE = cube.HERE
GRIDS = {"main": (1., 64, .4, 48), "wide": (1., 80, .4, 64), "fine": (.75, 63, .3, 48)}
KEY = "h width dt inner sign pattern"
START = "q_fold delta critical k energy extra q0"
HISTORY = "time q loss error center q12 q30 peak odd drift"


class Solver(release.Solver):
    def __init__(self):
        super().__init__()
        lib = HERE/"open.so"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                        "-shared", "-fPIC", str(HERE/"open.cpp"), "-o", str(lib)], check=True)
        self.damped = C.CDLL(str(lib)).damped
        i, d, p = C.c_int, C.c_double, C.c_void_p
        self.damped.argtypes = [i, d, d, i, p, p, p]
        self.damped.restype = d

    def run(self, cur, old, h, dt, gamma, steps):
        loss = self.damped(len(gamma), h, dt, steps, gamma.ctypes.data,
                           cur.ctypes.data, old.ctypes.data)
        return (old, cur, loss) if steps % 2 else (cur, old, loss)


def controls(solver):
    release.controls(solver)
    n, h, dt = 9, 1., .4
    u = np.ones((n, n, n))
    v = np.pad(np.random.default_rng(34).normal(scale=.1, size=(n-2,)*3), 1)
    a, b, _ = release.launch(solver, h, dt, u, v, .97, 0.)
    q = solver.sample(a, b, h, dt)[0]
    expected = solver.advance(a.copy(), b.copy(), h, dt, 5)
    for g in (0., .6):
        x, y, loss = solver.run(a.copy(), b.copy(), h, dt, np.full_like(v, g), 5)
        assert abs(q-loss-solver.sample(x, y, h, dt)[0]) < 1e-12
        if not g:
            np.testing.assert_allclose((x, y), expected, atol=1e-13)
        else:
            assert loss > 0


def prepare(grid):
    h, width, dt, inner = grid
    c = cube.Cube(grid[:3])
    minimum = c.minimum()
    delta = .25
    info = release.prepare(c, minimum, delta)
    u, v, omega, radial, angular = info[:5]
    axis = h*np.arange(-c.n, c.n+1)
    a = abs(axis)
    x = np.maximum(a[:, None, None], np.maximum(a[None, :, None], a[None, None, :]))
    gamma = .8*(np.maximum(x-inner, 0)/(width-inner))**2
    spherical = c.sum3(axis*axis)
    cut = np.flatnonzero(spherical <= 30**2)
    square = spherical/100
    square *= sqrt(release.norm2(v, radial)/release.norm2(v, square))
    return (info, gamma, cut, square, delta)


def cases(grid, prepared):
    info, gamma, cut, square, delta = prepared
    critical, v, radial, angular = info[6], info[1], info[3], info[4]
    h = grid[0]
    yield 0, "still", 0., 0., radial
    goal = shape.increments(v, radial, h)(.85*critical)
    for name, field in (("standard", radial), ("quadratic", square),
                        ("uneven_standard", radial+.4*angular),
                        ("uneven_quadratic", square+.4*angular)):
        if grid != GRIDS["main"] and not name.startswith("uneven"):
            continue
        cost = shape.increments(v, field, h)
        k = .85*critical
        for _ in range(6):
            extra = cost(k)
            if abs(extra/goal-1) < 1e-11:
                break
            k *= sqrt(goal/extra)
        assert abs(extra/goal-1) < 1e-10
        for sign in (-1, 1):
            yield sign, name, sign*k, extra, field


def trial(solver, grid, prepared, case):
    sign, name, k, extra, field = case
    key = (*grid, sign, name)
    h, width, dt, inner = grid
    info, gamma, cut, square, delta = prepared
    u, v, omega = info[:3]
    critical, target = info[6], info[-1]
    cur, old, energy = release.launch(solver, h, dt, u, v, omega, k*field)
    loss = 0.
    steps = round(30/dt)
    assert abs(steps*dt-30) < 1e-10
    keep = grid == GRIDS["main"] and name.startswith("uneven") and sign < 0
    rows, frames = [], []
    for t in range(0, 6001, 30):
        if t:
            cur, old, dl = solver.run(cur, old, h, dt, gamma, steps)
            loss += dl
        q, core, center, odd, drift = solver.sample(cur, old, h, dt)
        if not t:
            start = (*key, target-delta, delta, critical, k, energy, extra, q)
        error = q+loss-target
        assert abs(error) < 1e-7
        x, y = [a.ravel()[cut] for a in cur[1:]]
        inside = h**3/dt*np.sum(old[1].ravel()[cut]*y-old[2].ravel()[cut]*x)
        power = cur[1]**2+cur[2]**2
        rows.append((*key, t, q, loss, error, center, core, inside, power.max(), odd, drift))
        if keep:
            frames.append(h*power.sum(axis=2))
        if t in (0, 1500, 3000, 6000):
            print(key, t, "inside", round(inside, 3), "out", round(loss, 4), flush=True)
    if keep:
        np.savez_compressed(HERE/f"open-{name}.npz", power=frames)
    return start, rows


def main():
    solver = Solver()
    controls(solver)
    selection = os.environ.get("OPEN_GRID", "all")
    if selection not in ("all", *GRIDS):
        raise ValueError("Choose main, wide, fine or all")
    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"history.csv").open("w", newline="") as b:
        writers = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        for writer, fields in zip(writers, (START, HISTORY)):
            writer.writerow((KEY+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for name, grid in GRIDS.items():
                if selection not in ("all", name):
                    continue
                prepared = prepare(grid)
                for start, rows in pool.map(lambda k: trial(solver, grid, prepared, k), cases(grid, prepared)):
                    for writer, file, batch in zip(writers, (a, b), ([start], rows)):
                        for row in batch:
                            shape.write(writer, row)
                        file.flush()


if __name__ == "__main__":
    main()
