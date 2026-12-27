"""Let radiation leave isolated moving peaks. Run python run.py 15."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
import os
import subprocess

import numpy as np

from isolate import HERE, charge, compile_solver, energy, extract, max_cube, source


BASE = (.75, 45, .25, 24, .8)
KEY = "h width dt inner gamma seed name outer mode"
OBS = ("time q q_sink q_cut energy half work defect half_cut q_error h_error "
       "x y z clearance q8 q12 q16 omega12 rms12 peak max12 n_shift")
NAMES = ("small", "large")


def cases():
    # Rebuild the same source at width 45 before varying the absorbing box.
    for seed in (1, 5, 2, 3, 4, 6, 7, 8):
        for name in NAMES:
            yield *BASE, seed, name, 14, "coupled"
    for seed in (1, 5):
        for name in NAMES:
            yield *BASE, seed, name, 14, "free"
            for outer in (12, 16):
                yield *BASE, seed, name, outer, "coupled"
    for setup in ((.75, 57, .25, 33, .8), (.75, 45, .25, 24, .4),
                  (.75, 45, .125, 24, .8), (.5, 45, .2, 24, .8)):
        for name in NAMES:
            yield *setup, 1, name, 14, "coupled"


def compile_sponge(*, block_sums=False):
    lib = HERE/"sponge.so"
    flags = ["-DBLOCK_SUMS"] if block_sums else []
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    *flags, "-shared", "-fPIC", str(HERE/"sponge.cpp"), "-o", str(lib)], check=True)
    step = C.CDLL(str(lib)).sponge
    i, d, p = C.c_int, C.c_double, C.c_void_p
    step.argtypes = [i, d, d, p, i, p, p, d, p, i]
    step.restype = None
    return step


def rim(coord, inner, strength):
    """Smooth onset on each face. Use the strongest of the six ramps."""
    a = np.abs(coord)
    width = a.max()*len(a)/(len(a)-1) if len(a) > 1 else 1.
    ramp = strength*(np.maximum(0, a-inner)/(width-inner))**2
    return np.maximum(np.maximum(ramp[:, None, None], ramp[None, :, None]), ramp)


def shift(layer, offset, n):
    """Integer translation and vacuum fill. Positive offset moves the box right."""
    start = (layer.shape[1]-n)//2+np.broadcast_to(offset, (3,))
    src = tuple(slice(max(0, i), min(i+n, len(layer[0]))) for i in start)
    dst = tuple(slice(max(0, -i), min(n, len(layer[0])-i)) for i in start)
    out = np.zeros((4, n, n, n))
    out[0] = 1
    out[(slice(None), *dst)] = layer[(slice(None), *src)]
    return out


def centroid(p, coord):
    w = p*p
    return np.array([w.sum(axis=ax)@coord for ax in ((1, 2), (0, 2), (0, 1))])/w.sum()


class Window:
    def __init__(self, step, f, old, setup, linear=False):
        self.h, width, self.dt, self.inner, strength = setup
        self.n = round(2*width/self.h)
        self.coord = (np.arange(self.n)+.5)*self.h-width
        self.gamma = rim(self.coord, self.inner, strength)
        self.step, self.linear = step, linear
        self.f, self.old = f, old
        assert self.gamma.shape == f.shape[1:] == old.shape[1:] == (self.n,)*3
        for a in (f, old, self.gamma):
            assert a.dtype == np.float64 and a.flags.c_contiguous
        self.sinks = np.zeros(3)
        self.offset = np.zeros(3, dtype=int)
        self.q_cut = self.half_cut = 0.
        self.n_shift = 0
        self.q0 = self.charges().sum()
        self.e0, self.half0 = self.measure()

    def invoke(self, steps, result):
        self.step(self.n, self.h, self.dt, self.gamma.ctypes.data, steps, self.f.ctypes.data,
                  self.old.ctypes.data, 4.5, result.ctypes.data, self.linear)

    def advance(self, duration):
        steps = round(duration/self.dt)
        assert steps > 0 and abs(steps*self.dt-duration) < 1e-9
        self.invoke(steps, self.sinks)
        if steps % 2:
            self.f, self.old = self.old, self.f

    def measure(self):
        result = np.empty(2)
        self.invoke(0, result)
        return result

    def charges(self):
        return charge(self.f, self.old, self.h, self.dt)

    def sample(self, time, move=True):
        p = self.f[2]**2+self.f[3]**2
        center = centroid(p, self.coord)
        pos = center+self.offset*self.h
        clearance = self.inner-abs(center).max()
        q = self.charges()
        total = q.sum()
        e, half = self.measure()
        lost, work, defect = self.sinks
        q_err = total+lost+self.q_cut-self.q0
        h_err = half+work+self.half_cut-defect-self.half0
        assert abs(q_err) < self.q0*1e-9 and abs(h_err) < self.e0*1e-9
        x, y, z = [(self.coord-c)**2 for c in center]
        r2 = x[:, None, None]+y[None, :, None]+z[None, None, :]
        inside = r2 <= 144
        core = q[inside].sum()
        inertia = p[inside].sum()
        omega = core/(self.h**3*inertia)
        rms = np.sqrt((p[inside]*r2[inside]).sum()/inertia)
        # Report the fraction of LAUNCH charge to avoid inflating a fading core.
        cube = max_cube(q, round(12/self.h))/self.q0
        row = (time, total, lost, self.q_cut, e, half, work, defect, self.half_cut, q_err,
               h_err, *pos, clearance, q[r2 <= 64].sum(), core, q[r2 <= 256].sum(),
               omega, rms, p.max(), cube, self.n_shift)
        # All readings refer to the state before the translation.
        if move and abs(center).max() >= 2.25:
            delta = np.rint(center/self.h).astype(int)
            self.f = shift(self.f, delta, self.n)
            self.old = shift(self.old, delta, self.n)
            self.offset += delta
            self.n_shift += 1
            self.q_cut += total-self.charges().sum()
            self.half_cut += half-self.measure()[1]
        return row, self.h*p.sum(axis=2)


def controls(step, coupled):
    rng = np.random.default_rng(15)
    for n in (1, 4, 9):
        f = rng.normal(scale=.1, size=(4, n, n, n))
        f[0] += 1
        old = f+.01*rng.normal(size=f.shape)
        for strength in (0., .6):
            setup = (.75, .375*n, .25, 0., strength)
            trial = Window(step, f.copy(), old.copy(), setup)
            trial.gamma.fill(strength)
            a, b = f.copy(), old.copy()
            coupled(n, .75, .25, strength, 3, a.ctypes.data, b.ctypes.data, 4.5)
            trial.advance(.75)
            np.testing.assert_allclose(trial.f, b, rtol=0, atol=1e-14)
            np.testing.assert_allclose(trial.old, a, rtol=0, atol=1e-14)
            nxt = a.copy()
            coupled(n, .75, .25, strength, 1, b.ctypes.data, nxt.ctypes.data, 4.5)
            np.testing.assert_allclose(trial.measure()[0], energy(b, (nxt-a)/.5, .75, 4.5))
            q, w, defect = trial.sinks
            np.testing.assert_allclose(trial.charges().sum()+q, trial.q0, atol=1e-12)
            np.testing.assert_allclose(trial.measure()[1]+w-defect, trial.half0, atol=1e-12)
    a = rng.normal(size=(4, 6, 6, 6))
    delta = np.array([1, -2, 0])
    b = shift(a, delta, 6)
    np.testing.assert_array_equal(b[:, :-1, 2:], a[:, 1:, :-2])
    assert np.all(b[0, -1] == 1) and not np.any(b[1:, :, :2])
    pad = shift(a, 0, 10)
    np.testing.assert_array_equal(shift(pad, 0, 6), a)


def horizon(key):
    if key[-1] == "free":
        return 440
    if key[:5] == BASE and key[5] in (1, 5) and key[-2] == 14:
        return 2040
    return 1040


def prepare(step, coupled, key):
    h, width, dt, inner, strength, seed, name, outer, mode = key
    coord = (np.arange(round(90/h))+.5)*h-45
    *layers, centers = source(coupled, coord, seed, dt)
    center = centers[NAMES.index(name)]
    pair, expected = extract(layers, coord, center, outer)
    del layers
    if width != 45:
        pair = [shift(f, 0, round(2*width/h)) for f in pair]
    trial = Window(step, *pair, key[:5], mode == "free")
    del pair
    assert abs(trial.q0-expected) < 1e-8
    start = (*key, *center, trial.q0, trial.e0, trial.half0)
    return trial, start


def simulate(step, coupled, key):
    trial, start = prepare(step, coupled, key)
    seed, name, outer, mode = key[5:]
    end = horizon(key)
    save = key[:5] == BASE and seed in (1, 5) and outer == 14
    frames, rows = [], []
    for t in range(40, end+1, 20):
        if t > 40:
            trial.advance(20)
        row, image = trial.sample(t, move=t < end)
        rows.append((*key, *row))
        if save:
            frames.append(image)
        if t in (100, 240, 440, 1040, 2040):
            print(f"{key} t={t} Q12={row[16]:.3f} Q={row[1]:.3f} peak={row[20]:.5f}",
                  flush=True)
    if save:
        np.savez_compressed(HERE/f"escape-{seed}-{name}-{mode}.npz", power=frames)
    return start, rows


def write(writer, row):
    writer.writerow(x if isinstance(x, str) else f"{x:.14g}" for x in row)


def main():
    step, coupled = compile_sponge(), compile_solver()
    controls(step, coupled)
    with (HERE/"starts.csv").open("w", newline="") as starts, \
         (HERE/"history.csv").open("w", newline="") as history:
        s, w = [csv.writer(file, lineterminator="\n") for file in (starts, history)]
        s.writerow((KEY+" x0 y0 z0 q0 e0 half0").split())
        w.writerow((KEY+" "+OBS).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for start, rows in pool.map(lambda key: simulate(step, coupled, key), cases()):
                write(s, start)
                for row in rows:
                    write(w, row)
                starts.flush()
                history.flush()


if __name__ == "__main__":
    main()
