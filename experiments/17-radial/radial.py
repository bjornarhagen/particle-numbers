"""Opposite radial currents on two steady shapes at each fixed charge."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
import os
import subprocess

import numpy as np

import modes
import profiles as p


HERE = p.HERE
BASE = (.25, 320, .1, 240)
KEY = "h width dt inner q0 branch"
KICKS = (.01, .0001)
END = 4000
LONG = 40000
STRIDE = 10


def cases():
    for q in (80, 70, 90, 68, 75):
        for branch in ("diffuse", "compact"):
            yield *BASE, q, branch
    for grid in ((.25, 320, .05, 240), (.125, 320, .05, 240), (.25, 448, .1, 336)):
        for branch in ("diffuse", "compact"):
            yield *grid, 80, branch


def compile_radial():
    lib = HERE/"radial.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(HERE/"radial.cpp"), "-o", str(lib)], check=True)
    step = C.CDLL(str(lib)).radial
    i, d, ptr = C.c_int, C.c_double, C.c_void_p
    step.argtypes = [i, d, d, i, ptr, ptr, ptr, ptr]
    step.restype = None
    return step


def profile(key):
    """Solve for the requested adjacent-layer charge, accounting for time stepping."""
    h, width, dt, inner, q, branch = key
    target = q
    for _ in range(8):
        r, u, v, w = p.at_charge(target, branch, h, width)
        omega = w*np.sqrt(1-(w*dt/2)**2)
        if abs(4*np.pi*h*omega*np.sum((r*v)**2)-q) < 1e-9:
            return r, u, v, w, omega
        target = q*w/omega
    raise ArithmeticError("Failed to match the adjacent-layer charge")


def start(state, dt, kick, *, pattern=None):
    r, u, v, w, omega = state
    phase = kick*r*r/(100+r*r) if pattern is None else kick*pattern
    f = np.array([r*(u-1), r*v*np.cos(phase), r*v*np.sin(phase)])
    velocity = np.array([np.zeros_like(r), -omega*f[2], omega*f[1]])
    acceleration = np.zeros_like(f)
    acceleration[:, 1:-1] = np.diff(f, n=2, axis=1)/r[1]**2
    d = 1-u*u
    acceleration[0] += r*u*(d-4.5*v*v)
    acceleration[1:] += f[1:]*(4.5*d-1-16*v*v)
    old = f+.5*dt**2*acceleration-dt*velocity
    e = p.energy(r[1:-1], np.array([u[1:-1], v[1:-1]]), omega)[0]
    change = np.sum(np.diff(f[1:], axis=1)**2)-np.sum(np.diff(r*v)**2)
    return f, old, e+2*np.pi*change/r[1]


def evolve(step, f, prev, h, dt, steps, gamma, removed):
    step(len(gamma), h, dt, steps, gamma.ctypes.data, f.ctypes.data,
         prev.ctypes.data, removed.ctypes.data)
    return (prev, f) if steps % 2 else (f, prev)


def controls(step):
    modes.controls()
    rng = np.random.default_rng(17)
    h, dt = .25, .1
    r = h*np.arange(17)
    cur, old = rng.normal(scale=.01, size=(2, 3, len(r)))
    cur[:, [0, -1]] = old[:, [0, -1]] = 0
    gamma = rng.random(len(r))
    loss = np.zeros(1)
    a, b = cur.copy(), old.copy()
    want = 0.
    for _ in range(7):
        u = 1+cur[0, 1:-1]/r[1:-1]
        v2 = (cur[1:, 1:-1]**2).sum(axis=0)/r[1:-1]**2
        force = np.diff(cur, n=2, axis=1)/h**2
        force[0] += r[1:-1]*u*(1-u*u-4.5*v2)
        force[1:] += cur[1:, 1:-1]*(4.5*(1-u*u)-1-16*v2)
        nxt = np.zeros_like(cur)
        nxt[:, 1:-1] = (2*cur[:, 1:-1]+dt**2*force-
                        old[:, 1:-1]*(1-gamma[1:-1]*dt/2))/(1+gamma[1:-1]*dt/2)
        want += .5*np.sum(gamma*(cur[1]*(nxt[2]-old[2])-cur[2]*(nxt[1]-old[1])))
        old, cur = cur, nxt
    a, b = evolve(step, a, b, h, dt, 7, gamma, loss)
    np.testing.assert_allclose(a, cur, atol=1e-13)
    np.testing.assert_allclose(b, old, atol=1e-13)
    np.testing.assert_allclose(loss[0], want, atol=1e-13)


def run(step, key):
    state = profile(key)
    r, u, v, w, omega = state
    h, width, dt, inner, q0, branch = key
    negatives, rate = modes.growth(r[1:-1], np.array([u[1:-1], v[1:-1]]), w, dt)
    gamma = .6*(np.maximum(0, r-inner)/(width-inner))**2
    steps = round(STRIDE/dt)
    assert np.isclose(steps*dt, STRIDE)
    rows, starts = [], []
    for kick in (0., *[s*k for k in KICKS for s in (1, -1)]):
        f, old, energy = start(state, dt, kick)
        start_key = (*key, kick)
        starts.append((*start_key, energy))
        removed = np.zeros(1)
        end = END if kick else 1000
        if branch == "diffuse" and abs(kick) == min(KICKS):
            end = LONG
        replay = key[:4] == BASE and q0 == 80 and abs(kick) == min(KICKS)
        frames = []
        for t in range(0, end+1, STRIDE):
            if t:
                f, old = evolve(step, f, old, h, dt, steps, gamma, removed)
            interval = 100
            if branch == "diffuse" and kick and t <= END:
                interval = STRIDE if t <= 1400 else 50
            if t % interval and not (replay and t <= END):
                continue
            q = 4*np.pi*h/dt*(old[1]*f[2]-old[2]*f[1])
            sink = removed[0]*(4*np.pi*h)
            total = q.sum()
            assert abs(total+sink-q0) < 1e-8
            center = (4*f[1:, 1]-.5*f[1:, 2])/(3*h)
            inside = [q[:i].sum()+q[i]/2 for i in (round(12/h), round(30/h))]
            if replay and t <= END:
                frames.append(q[:round(100/h)+1]/h)
            if not t % interval:
                rows.append((*start_key, t, total, sink, *inside, np.linalg.norm(center)))
        if replay:
            label = "in" if kick > 0 else "out"
            np.savez_compressed(HERE/f"shells-{branch}-{label}.npz", density=frames)
    print(key, "rate", round(rate, 7), "last Q12",
          [round(float(row[-3]), 3) for row in rows if row[-6] == END], flush=True)
    return (*key, w, omega, negatives, rate, v[0]), starts, rows


def main():
    step = compile_radial()
    controls(step)
    columns = ("w omega negatives rate v0", "kick energy", "kick time q removed q12 q30 v_center")
    with (HERE/"modes.csv").open("w", newline="") as a, \
         (HERE/"starts.csv").open("w", newline="") as b, \
         (HERE/"history.csv").open("w", newline="") as c:
        files = a, b, c
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for writer, fields in zip(writers, columns):
            writer.writerow((KEY+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for mode, starts, rows in pool.map(lambda key: run(step, key), cases()):
                for file, writer, batch in zip(files, writers, ([mode], starts, rows)):
                    for row in batch:
                        writer.writerow([x if isinstance(x, str) else f"{x:.13g}" for x in row])
                    file.flush()


if __name__ == "__main__":
    main()
