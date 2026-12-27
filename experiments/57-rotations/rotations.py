"""Head-on collisions with and without charge reversal. Run python run.py 57."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
import math
import os
from pathlib import Path
import subprocess

import numpy as np

import profiles


HERE = Path(__file__).resolve().parent
KEY = "h dt radial halfwidth speed left right offset"
START = KEY+" omega phi_l phi_r tick fraction before_re before_im after_re after_im"
HISTORY = (KEY+" time ql qr pos neg sinkl sinkr transfer energy half work defect "
           "total slab4 slab8 lz lr lp lq rz rr rp rq")


def cases():
    for h in (.5, .25):
        for speed in (.28, .52):
            for sign in (-1, 1):
                for offset in range(3):
                    yield h, .4*h, 56, 104, speed, 1, sign, offset
            yield h, .4*h, 56, 104, speed, 1, 0, 0
    for speed in (.28, .52):
        yield .5, .2, 72, 128, speed, 1, -1, 0
        yield .5, .2, 56, 104, speed, -1, 1, 0


def solver():
    library = HERE/"axial.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-shared", "-fPIC",
                    "-O3", "-ffp-contract=off", str(HERE/"axial.cpp"), "-o", str(library)],
                   check=True)
    axial = C.CDLL(str(library)).axial
    i, d, p = C.c_int, C.c_double, C.c_void_p
    axial.argtypes = [i, i, d, d, i, p, p, p, p]
    axial.restype = None

    def evolve(h, dt, steps, cur, old, damping, out):
        assert cur.shape == old.shape == (3, *damping.shape)
        assert damping.shape[1] % 2 == 0 and out.shape == ((5,) if steps else (2,))
        arrays = cur, old, damping, out
        assert all(x.flags.c_contiguous and x.dtype == np.float64 for x in arrays)
        axial(*damping.shape, h, dt, steps, *(x.ctypes.data for x in arrays))
        return (old, cur) if steps % 2 else (cur, old)

    return evolve


def test_solver(evolve):
    """Compare one step with NumPy flux differences on an asymmetric small grid."""
    h, dt = .5, .2
    rng = np.random.default_rng(57)
    cur = rng.normal(size=(3, 5, 10))*.12
    cur[0] += 1
    old = cur+rng.normal(size=cur.shape)*.02
    gamma = rng.random(cur.shape[1:])
    faces = np.arange(6)[:, None]*h
    r = faces[:-1]+h/2
    radial = np.diff(np.pad(np.diff(cur, axis=1), ((0, 0), (1, 1), (0, 0)))*faces, axis=1)/r
    axial = np.diff(np.pad(cur, ((0, 0), (0, 0), (1, 1)), "edge"), 2, axis=2)
    u, x, y = cur
    p = x*x+y*y
    force = 4.5*(1-u*u)-1-16*p
    acc = (radial+axial)/h**2+np.array([u*(1-u*u-4.5*p), x*force, y*force])
    expected = cur+((cur-old)*(1-dt*gamma/2)+dt**2*acc)/(1+dt*gamma/2)
    before, after, ledger = np.zeros(2), np.zeros(2), np.zeros(5)
    evolve(h, dt, 0, cur, old, gamma, before)
    nxt, now = evolve(h, dt, 1, cur, old, gamma, ledger)
    evolve(h, dt, 0, nxt, now, gamma, after)
    np.testing.assert_allclose(nxt, expected, atol=1e-14, rtol=0)
    transfer = 2*np.pi*dt*np.sum(r[:, 0]*(x[:, 5]*y[:, 4]-x[:, 4]*y[:, 5]))
    assert abs(transfer-ledger[2]) < 1e-13
    assert abs(after[1]+ledger[3]-ledger[4]-before[1]) < 1e-12


def collide(key, profile, evolve):
    h, dt, radius, width, speed, left, right, offset = key
    r, u, v, omega = profile
    rho = h*(.5+np.arange(round(radius/h)))[:, None]
    z = h*(.5+np.arange(round(2*width/h)))[None, :]-width
    volume = 2*np.pi*h*h*rho
    damping = .8*np.maximum(0, np.maximum((rho-radius+16)/16, (abs(z)-width+24)/24))**2
    gamma = 1/math.sqrt(1-speed**2)
    tc = 24/speed
    phi_l = -left*omega*tc/gamma
    phi_r = offset*math.pi/2-right*omega*tc/gamma

    def layer(t):
        state = np.zeros((3, *damping.shape))
        state[0] = 1
        for center, b, sign, phi in ((-24, speed, left, phi_l), (24, -speed, right, phi_r)):
            if sign:
                distance = np.hypot(rho, gamma*(z-center-b*t))
                phase = phi+sign*omega*gamma*(t-b*(z-center))
                state[0] += np.interp(distance, r, u)-1
                amplitude = np.interp(distance, r, v)
                state[1] += amplitude*np.cos(phase)
                state[2] += amplitude*np.sin(phase)
        return state

    cur, old = layer(0), layer(-dt)
    middle = z.size//2
    eligible = [np.s_[:round((radius-16)/h), a:b] for a, b in
                ((round(24/h), middle), (middle, z.size-round(24/h)))]
    ledger = np.zeros(5)
    tick = math.floor(tc/dt)
    start = [*key, omega, phi_l, phi_r, tick, tc/dt-tick]
    history = []
    last = 0
    samples = range(0, round(2*math.ceil(tc)/dt)+1, round(2/dt))
    for step in sorted(set(samples) | {tick, tick+1}):
        if step > last:
            cur, old = evolve(h, dt, step-last, cur, old, damping, ledger)
        last = step
        if step in (tick, tick+1):
            start.extend(cur[1:, 0, middle-1:middle+1].mean(axis=1))
        if step not in samples:
            continue
        energy = np.zeros(2)
        evolve(h, dt, 0, cur, old, damping, energy)
        power = cur[1]**2+cur[2]**2
        density = (power*volume).sum(axis=0)
        charge = (old[1]*cur[2]-old[2]*cur[1])*(volume/dt)
        ql, qr = charge[:, :middle].sum(), charge[:, middle:].sum()
        pos, neg = np.maximum(charge, 0).sum(), np.minimum(charge, 0).sum()
        peaks = []
        for region in eligible:
            view = power[region]
            i, j = np.unravel_index(view.argmax(), view.shape)
            center = z[0, j+region[1].start]
            ball = rho**2+(z-center)**2 <= 64
            peaks.extend((center, rho[i, 0], view[i, j], charge[ball].sum()))
        history.append((*key, round(step*dt), ql, qr, pos, neg, *ledger[:3], *energy,
                        *ledger[3:], density.sum(), density[abs(z[0]) <= 4].sum(),
                        density[abs(z[0]) <= 8].sum(), *peaks))
    assert np.isfinite(start).all() and np.isfinite(history).all()
    return start, history


def main():
    evolve = solver()
    test_solver(evolve)
    profile = profiles.at_charge(110, "compact", h=.0625, width=128)
    with (HERE/"starts.csv").open("w", newline="") as a, (HERE/"history.csv").open("w", newline="") as b:
        starts, history = (csv.writer(f, lineterminator="\n") for f in (a, b))
        starts.writerow(START.split())
        history.writerow(HISTORY.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for start, rows in pool.map(lambda case: collide(case, profile, evolve), cases()):
                starts.writerow(start)
                history.writerows(rows)
                print("Measured", start[:8], flush=True)


if __name__ == "__main__":
    main()
