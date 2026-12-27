"""Release two stationary clouds with independently signed pushes. Run python run.py 65."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
from itertools import product
from math import asin, pi, sqrt
import os
from pathlib import Path
import subprocess

import numpy as np

import profiles


HERE = Path(__file__).resolve().parent
KEY = "id h dt radius width wl wr offset sl sr"
START = KEY+" carrier_l carrier_r ql qr energy half"
HISTORY = ("id time ql qr sinkl sinkr transfer work defect flux energy half mid "
           "lpeak lcenter lwidth lq12 rpeak rcenter rwidth rq12")
GRIDS = ((.5, .2, 48, 80), (.5, .2, 72, 104), (1/3, 2/15, 48, 80))


def cases():
    for i, grid in enumerate(GRIDS):
        for wr, offset in ((.978, 0), (.978, 1), (.980, 0))[:1 if i else 3]:
            for sl, sr in product((-1, 1), repeat=2):
                yield *grid, .984, wr, offset, sl, sr
        for s in (-1, 1):
            yield *grid, .984, 0., 0, s, 0
            yield *grid, 0., .978, 0, 0, s
            if i == 0:
                yield *grid, 0., .980, 0, 0, s


def compile_solver():
    out = HERE/"flux.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-shared", "-fPIC",
                    "-ffp-contract=off", str(HERE/"flux.cpp"), "-o", str(out)], check=True)
    kernel = C.CDLL(str(out)).flux
    i, d, p = C.c_int, C.c_double, C.c_void_p
    kernel.argtypes = [i, i, d, d, i, p, p, p, p]
    kernel.restype = None

    def evolve(h, dt, steps, cur, old, gamma, ledger):
        arrays = cur, old, gamma, ledger
        assert all(a.flags.c_contiguous and a.dtype == np.float64 for a in arrays)
        assert cur.shape == old.shape == (3, *gamma.shape) and gamma.shape[1] % 2 == 0
        assert ledger.size == (6 if steps else 2)
        kernel(*gamma.shape, h, dt, steps, *(a.ctypes.data for a in arrays))
        return (old, cur) if steps % 2 else (cur, old)

    return evolve


def control(evolve):
    """Check split half-step energy changes on a non-symmetric, damped grid."""
    rng = np.random.default_rng(65)
    h, dt = .5, .2
    m, n = 5, 12
    now = rng.normal(scale=.2, size=(3,m,n))
    now[0] += 1
    old = now+rng.normal(scale=.04, size=now.shape)
    gamma = rng.random((m,n))
    volume = 2*pi*h**3*(np.arange(m)+.5)[:, None]
    ledger = np.zeros(6)
    nxt, _ = evolve(h, dt, 1, now.copy(), old.copy(), gamma, ledger)

    def halves(density):
        return (volume*density).reshape(m, 2, n//2).sum(axis=(0,2))

    def energy(a, b):
        p, q = (np.sum(x[1:]**2, axis=0) for x in (a,b))
        x, y = 1-a[0]**2, 1-b[0]**2
        potential = .25*(x*y-4.5*(x*q+y*p)+16*p*q)+.5*np.sum(a[1:]*b[1:], axis=0)
        density = potential+.5*np.sum(((a-b)/dt)**2, axis=0)
        bonds = (np.diff(a, axis=1)*np.diff(b, axis=1)).sum(axis=0)
        weight = np.arange(1, m)[:, None]/(np.arange(m-1)+.5)[:, None]
        density[:-1] += .5*bonds*weight/h**2
        bonds = (np.diff(a, axis=2)*np.diff(b, axis=2)).sum(axis=0)
        density[:, :-1] += .25*bonds/h**2
        density[:, 1:] += .25*bonds/h**2
        return halves(density)

    d, p = 1-now[0]**2, now[1]**2+now[2]**2
    effect = (nxt-old)*(nxt+old-2*now)
    defect = -.25*halves((d-4.5*p)*effect[0]+(4.5*d-16*p)*(effect[1]+effect[2]))
    work = halves(gamma*np.sum((nxt-old)**2, axis=0)/(4*dt))
    change = energy(nxt, now)-energy(now, old)+work-defect
    assert abs(ledger[5]) > .001
    np.testing.assert_allclose(change, [-ledger[5], ledger[5]], rtol=0, atol=1e-11)


def initial(grid, clouds, shapes):
    h, dt, radius, width = grid
    r = h*(np.arange(round(radius/h))+.5)[:, None]
    z = h*(np.arange(round(2*width/h))+.5)[None, :]-width
    damping = .8*np.maximum(0, np.maximum((r-radius+16)/16, (abs(z)-width+24)/24))**2
    cur = np.zeros((3, *damping.shape))
    cur[0] = 1
    velocity = np.zeros_like(cur)
    wl, wr, off, sl, sr = clouds
    for center, w, sign, flip in ((-24, wl, sl, 0), (24, wr, sr, off)):
        if not w:
            continue
        radial, u, v, _ = shapes[w]
        a = np.hypot(r, z-center)
        cur[0] += np.interp(a, radial, u)-1
        phase = sign*.005*a*a/(100+a*a)
        field = (-1)**flip*np.interp(a, radial, v)*np.exp(1j*phase)
        rate = w*sqrt(1-(w*dt/2)**2)
        cur[1] += field.real
        cur[2] += field.imag
        velocity[1] -= rate*field.imag
        velocity[2] += rate*field.real

    edges = np.arange(r.size+1)[:, None]*h
    radial = np.diff(np.pad(np.diff(cur, axis=1), ((0,0), (1,1), (0,0)))*edges, axis=1)/r
    axial = np.diff(np.pad(cur, ((0,0), (0,0), (1,1)), mode="edge"), 2, axis=2)
    acceleration = (radial+axial)/h**2-damping*velocity
    d = 1-cur[0]**2
    power = cur[1]**2+cur[2]**2
    acceleration[0] += cur[0]*(d-4.5*power)
    acceleration[1:] += cur[1:]*(4.5*d-1-16*power)
    old = cur-dt*velocity+.5*dt**2*acceleration
    return cur, old, damping, r, z


def trial(key, evolve, shapes):
    index, h, dt, radius, width, wl, wr, *_ = key
    cur, old, damping, r, z = initial(key[1:5], key[5:], shapes)
    volume = 2*pi*h*h*r
    m = z.size//2
    sides = []
    for lo, hi, center in ((round(24/h), m, -24), (m, z.size-round(24/h), 24)):
        region = np.s_[:round((radius-16)/h), lo:hi]
        sides.append((region, z[:, lo:hi], r[region[0]], volume[region[0]], r*r+(z-center)**2 <= 144))
    stride = round(4/dt)
    assert abs(stride*dt-4) < 1e-10
    ledger, history = np.zeros(6), []
    for t in range(0, 4001, 4):
        if t:
            cur, old = evolve(h, dt, stride, cur, old, damping, ledger)
        charge = (old[1]*cur[2]-old[2]*cur[1])*(volume/dt)
        ql, qr = charge[:, :m].sum(), charge[:, m:].sum()
        energy = np.zeros(2)
        evolve(h, dt, 0, cur, old, damping, energy)
        power = cur[1]**2+cur[2]**2
        middle = power[:, m-1:m+1].max()
        values = []
        for region, axis, rho, vol, ball in sides:
            p = power[region]
            weight = p*p*vol
            mass = weight.sum()
            center = (weight*axis).sum()/mass
            size = np.sqrt((weight*(rho*rho+(axis-center)**2)).sum()/mass)
            values.extend((p.max(), center, size, charge[ball].sum()))
        if not t:
            carriers = [2*asin(w*dt/2)/dt for w in (wl, wr)]
            start = (*key, *carriers, ql, qr, *energy)
        history.append((index, t, ql, qr, *ledger, *energy, middle, *values))
    assert np.isfinite(history).all()
    print("Measured", key, flush=True)
    return start, history


def main():
    evolve = compile_solver()
    control(evolve)
    shapes = {w: profiles.at_frequency(w, h=.0625, width=128) for w in (.978, .980, .984)}
    with (HERE/"starts.csv").open("w", newline="") as a, (HERE/"history.csv").open("w", newline="") as b:
        start, history = (csv.writer(f, lineterminator="\n") for f in (a,b))
        start.writerow(START.split())
        history.writerow(HISTORY.split())
        keys = [(i, *group) for i, group in enumerate(cases())]
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for record, rows in pool.map(lambda k: trial(k, evolve, shapes), keys):
                start.writerow(record)
                history.writerows([[f"{v:.13g}" for v in row] for row in rows])
                a.flush()
                b.flush()


if __name__ == "__main__":
    main()
