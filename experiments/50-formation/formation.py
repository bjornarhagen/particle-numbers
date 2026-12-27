"""Look for spatial winding in an initially untwisted, rotating 3D medium."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, sin
import os
from pathlib import Path

import numpy as np

import binding
from cloud import orbital
import detector
from escape import Window, compile_sponge

HERE = Path(__file__).resolve().parent
BASE = (1., 32, .25, 24)
FINE = (2/3, 32, 1/6, 24)
WIDE = (1., 40, .25, 32)
W = .85
KEY = "h width dt inner mode seed shear kick"
HEADERS = {"starts": KEY+" jump q0 jz_q half0 energy0 delta_half",
           "history": KEY+" time after q sink work defect half error peak x y z q8 core shell local faces small best_small large best_large bound",
           "turns": KEY+" time after x y z nx ny nz strength q8 peak core shell local"}


def cases():
    yield *BASE, "prepared", 0, 0, 1
    yield *BASE, "flat", 0, 0, 1
    for seed in range(1, 5):
        for shear in (0, -1, 1):
            yield *BASE, "noisy", seed, shear, 1
    for setup, mode, kick in ((BASE, "free", 1), (BASE, "noisy", 0),
                              (WIDE, "noisy", 1), (FINE, "noisy", 1)):
        for shear in (0, -1, 1):
            yield *setup, mode, 1, shear, kick


def noise(coord, rng):
    x, y, z = np.ix_(coord, coord, coord)
    out = np.zeros((len(coord),)*3)
    for _ in range(12):
        k = rng.normal(size=3)
        a, b, c = k*rng.uniform(.18, .42)/np.linalg.norm(k)
        out += np.sin(a*x+b*y+c*z+rng.uniform(0, 2*np.pi))
    return out/np.sqrt(6.)


def medium(coord, mode, seed, shear):
    """Flat bulk with a smooth envelope. No real phase cut in the support."""
    x, y, z = np.ix_(coord, coord, coord)

    def taper(r, edge):
        return .5+.5*np.cos(np.pi*np.clip((abs(r)-edge)/8, 0, 1))

    weight = taper(x, 14)*taper(y, 10)*taper(z, 12)
    amplitude = np.sqrt((1-W*W)/(4.5**2-16))*weight
    phase = .017*shear*x*y+np.zeros_like(weight)
    if seed:
        rng = np.random.default_rng(seed)
        amplitude *= 1+.1*np.tanh(noise(coord, rng))
        phase += .52*noise(coord, rng)
    support = amplitude > 0
    jump = 0.
    for d in range(3):
        inside = np.diff(support.astype(int), axis=d) == 0
        inside &= np.take(support, np.arange(len(coord)-1), axis=d)
        jump = max(jump, np.max(abs(np.diff(phase, axis=d))[inside], initial=0.))
    assert jump < np.pi/2
    u = np.sqrt(1-4.5*amplitude**2) if mode != "free" else np.ones_like(weight)
    return np.array([u, np.zeros_like(u), amplitude*np.cos(phase), amplitude*np.sin(phase)]), jump


def prepared(coord):
    """Transfer a known one-turn profile from 07 to the test grid."""
    profile, _ = binding.relax(.5, 24, 4.5, 500, False)
    x, y, z = np.ix_(coord, coord, coord)
    rho = np.hypot(x, y)
    radius = np.hypot(rho, z)
    taper = .5-.5*np.cos(np.pi*np.clip((24-radius)/3, 0, 1))
    i, j = (np.clip(s/.5-.5, 0, profile.shape[1]-1) for s in (rho, abs(z)))
    a, b = (np.minimum(s.astype(int), profile.shape[1]-2) for s in (i, j))
    t, u = i-a, j-b

    def lift(field):
        return ((1-t)*((1-u)*field[a, b]+u*field[a, b+1])
                + t*((1-u)*field[a+1, b]+u*field[a+1, b+1]))

    real = 1+(lift(profile[0])-1)*taper
    v = (x+1j*y)/rho*lift(profile[2])*taper
    return np.array([real, np.zeros_like(real), v.real, v.imag])


def launch(step, case):
    h, width, dt, inner, mode, seed, shear, kick = case
    n = round(2*width/h)
    coord = (np.arange(n)+.5)*h-width
    if mode == "prepared":
        f, jump = prepared(coord), None
        omega = 500/(h**3*np.sum(f[2:]**2))
    else:
        f, jump = medium(coord, mode, seed, shear)
        omega = sin(2*asin(W*dt/2))/dt
    speed = np.zeros_like(f)
    speed[2], speed[3] = -omega*f[3], omega*f[2]
    jz = orbital(f, speed, coord)
    # One Taylor step back from the specified centered velocity. Damping
    # vanishes on the support of the initial fields and their perturbations.
    old = f.copy()
    zero = np.zeros_like(f[0])
    ignored = np.zeros(3)
    free = mode == "free"
    step(n, h, dt, zero.ctypes.data, 1, f.ctypes.data, old.ctypes.data, 4.5,
         ignored.ctypes.data, free)
    old += f
    old *= .5
    old -= dt*speed
    window = Window(step, f, old, (h, width, dt, inner, .8), free)
    expected = h**3*omega*np.sum(f[2:]**2)
    assert abs(window.q0-expected) < expected*1e-10
    return window, jump, jz/window.q0


def disturb(window):
    old_half = window.measure()[1]
    angle = .18*noise(window.coord, np.random.default_rng(6121))
    c, s = np.cos(angle), np.sin(angle)
    for f in (window.old, window.f):
        f[2], f[3] = c*f[2]-s*f[3], s*f[2]+c*f[3]
    return window.measure()[1]-old_half


def concentration(coord, p, q, point):
    axes = [slice(np.searchsorted(coord, c-12-1e-9),
                  np.searchsorted(coord, c+12+1e-9)) for c in point]
    a, b, c = np.ix_(*[(coord[sl]-x)**2 for sl, x in zip(axes, point)])
    r2 = a+b+c
    region = p[tuple(axes)]
    inside = r2 <= 64+1e-9
    core, peak = region[inside].mean(), region[inside].max()
    shell = region[~inside & (r2 <= 144+1e-9)].mean()
    q8 = q[tuple(axes)][inside].sum()
    local = int(q8 >= 100 and peak >= .16 and core >= 2*shell)
    return q8, peak, core, shell, local


def observe(window, tag, delta, history, turns):
    f, h, coord, inner = window.f, window.h, window.coord, window.inner
    power = f[2]**2+f[3]**2
    q = window.charges()
    peak_index = np.flatnonzero(abs(coord) <= inner-12)
    view = power[np.ix_(peak_index, peak_index, peak_index)]
    point = coord[peak_index[np.array(np.unravel_index(view.argmax(), view.shape))]]
    q8, peak, core, shell, local = concentration(coord, power, q, point)
    sink, work, defect = window.sinks
    half = window.measure()[1]
    error = half+work-defect-window.half0-delta
    assert abs(q.sum()+sink-window.q0) < window.q0*1e-8
    assert abs(error) < window.e0*1e-8
    count, small, main = detector.scan(f[2:], h, limit=inner-6)
    if tag[-2] == 0 and tag[4] != "prepared":
        assert not len(small) and not len(main)
    bound = 0
    for face in main:
        stats = (None, None, None, None, 0)
        if np.max(abs(face[:3])) <= inner-12:
            stats = concentration(coord, power, q, face[:3])
        bound += stats[-1]
        turns.append((*tag, *face, *stats))
    history.append((*tag, q.sum(), sink, work, defect, half, error, peak, *point, q8,
                    core, shell, local, count, len(small), small[:, -1].max(initial=0),
                    len(main), main[:, -1].max(initial=0), bound))


def run(step, case):
    window, jump, jz = launch(step, case)
    history, turns = [], []
    delta = 0.
    for time in range(0, 241, 2):
        if time:
            window.advance(2)
        observe(window, (*case, time, 0), delta, history, turns)
        if time == 120 and case[-1]:
            delta = disturb(window)
            observe(window, (*case, time, 1), delta, history, turns)
    initial = (*case, jump, window.q0, jz, window.half0, window.e0, delta)
    print(case, "large faces", len(turns), "localized", sum(r[-1] for r in turns), flush=True)
    return [initial], history, turns


def main():
    step = compile_sponge(block_sums=True)
    with (HERE/"starts.csv").open("w", newline="") as a, \
         (HERE/"history.csv").open("w", newline="") as b, \
         (HERE/"turns.csv").open("w", newline="") as c:
        files = (a, b, c)
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for writer, header in zip(writers, HEADERS.values()):
            writer.writerow(header.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for trial in pool.map(lambda case: run(step, case), cases()):
                for stream, writer, rows in zip(files, writers, trial):
                    writer.writerows(rows)
                    stream.flush()


if __name__ == "__main__":
    main()
