"""Predict integrated charge and energy flux from static profiles. Run python run.py 71."""
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import product
from math import asin, pi, sin
import os
from pathlib import Path

import numpy as np

import coupling
import profiles


HERE = Path(__file__).resolve().parent
START = ("id source h dt radius width distance wl wr offset omega_l omega_r "
         "amplitude_q amplitude_e")
FIELDS = "time ql qr sinkl sinkr transfer work defect flux energy half mid lpeak lcenter rpeak rcenter"
HISTORY = "id "+FIELDS+" single_q single_e predicted_q predicted_e"
NEW = ((24, .978, 1), (24, .978, -1), (24, .979, 0), (20, .978, 0), (28, .978, 0))


def cases():
    for grid in (coupling.GRIDS[0], coupling.GRIDS[2]):
        for distance, w, angle in NEW:
            yield "new", *grid, distance, .984, w, angle
        for distance in (20, 24, 28):
            yield "new", *grid, distance, .984, 0., 0
            yield "new", *grid, distance, 0., .978, 0
        yield "new", *grid, 24, 0., .979, 0
    for i, grid in enumerate(coupling.GRIDS):
        for w, angle in ((.978, 0), (.978, 2), (.980, 0))[:1 if i else 3]:
            yield "old", *grid, 24, .984, w, angle


def predict(key, profiles_by_w):
    source, h, dt, radius, width, distance, wl, wr, offset = key
    left, right = (2*asin(w*dt/2)/dt for w in (wl,wr))
    if not wl or not wr:
        return left, right, 0., 0.
    rho = (np.arange(round(radius/h))+.5)*h
    vol_over_h2 = 2*pi*rho

    def values(w):
        grid, _, v, _ = profiles_by_w[w]
        return [np.interp(np.hypot(rho, distance+dz), grid, v) for dz in (-h/2, h/2)]

    a, c = values(wl)
    e, b = values(wr)
    charge = vol_over_h2@(a*e-b*c)
    energy = vol_over_h2@((a-c)*(b+e)*sin(right*dt)-(b-e)*(a+c)*sin(left*dt))/(2*dt)
    return left, right, charge, energy


def start(key, profiles_by_w, evolve):
    _, h, dt, radius, width, distance, wl, wr, offset = key
    rho = ((np.arange(round(radius/h))+.5)*h)[:, None]
    z = ((np.arange(round(2*width/h))+.5)*h-width)[None, :]
    gamma = .8*np.maximum(0, np.maximum((rho-radius+16)/16, (abs(z)-width+24)/24))**2
    cur = np.zeros((3, *gamma.shape))
    cur[0] = 1.
    velocity = np.zeros_like(cur)
    for center, w, angle in ((-distance, wl, 0), (distance, wr, offset)):
        if w:
            r, u, v, _ = profiles_by_w[w]
            position = np.hypot(rho, z-center)
            cur[0] += np.interp(position, r, u)-1
            field = (1j**angle)*np.interp(position, r, v)
            cur[1] += field.real
            cur[2] += field.imag
            rate = w*np.sqrt(1-(w*dt/2)**2)
            velocity[1] -= rate*field.imag
            velocity[2] += rate*field.real
    # One throwaway step with both layers identical gives d² times the
    # undamped force divided by (1 + d γ/2). Reconstruct the centered launch.
    nxt, _ = evolve(h, dt, 1, cur, cur.copy(), gamma, np.zeros(6))
    old = cur+(.5*(nxt-cur)-dt*velocity)*(1+dt*gamma/2)
    return cur, old, gamma, rho, z


def simulate(key, prepared, evolve):
    _, h, dt, radius, width, *_ = key
    cur, old, gamma, rho, z = start(key, prepared, evolve)
    vol = 2*pi*h*h*rho
    m = z.size//2
    regions = [np.s_[:round((radius-16)/h), a:b]
               for a,b in ((round(24/h),m),(m,z.size-round(24/h)))]
    stride = round(4/dt)
    assert abs(stride*dt-4) < 1e-10
    ledger = np.zeros(6)
    rows = []
    for time in range(0, 1301, 4):
        if time:
            cur, old = evolve(h, dt, stride, cur, old, gamma, ledger)
        energy = np.zeros(2)
        evolve(h, dt, 0, cur, old, gamma, energy)
        charge = (old[1]*cur[2]-old[2]*cur[1])*(vol/dt)
        power = cur[1]**2+cur[2]**2
        measures = []
        for region in regions:
            p = power[region]
            weight = p*p*vol[region[0]]
            measures.extend((p.max(), (weight*z[:, region[1]]).sum()/weight.sum()))
        rows.append((time, charge[:, :m].sum(), charge[:, m:].sum(), *ledger, *energy,
                     power[:, m-1:m+1].max(), *measures))
    assert np.isfinite(rows).all()
    print("Measured", key, flush=True)
    return dict(zip(FIELDS.split(), np.array(rows).T, strict=True))


def read_old():
    with (HERE/"starts65.csv").open() as f:
        ids = {}
        for r in csv.DictReader(f):
            key = tuple(float(r[k]) for k in "h dt radius width wl wr offset sl sr".split())
            ids[key] = int(r["id"])
    data = {k: [] for k in ids.values()}
    with (HERE/"history65.csv").open() as f:
        for row in csv.DictReader(f):
            data[int(row["id"])].append([float(row[k]) for k in FIELDS.split()])
    return {k: np.array(data[i]).T for k,i in ids.items()}


def old_means(key, data):
    _, h, dt, radius, width, _, wl, wr, off = key
    grid = h, dt, radius, width
    pair, reference = [], []
    for l,r in product((-1,1), repeat=2):
        pair.append(data[(*grid, wl, wr, off/2, l, r)])
        reference.append(data[(*grid, wl, 0, 0, l, 0)]+data[(*grid, 0, wr, 0, 0, r)])
    out = dict(zip(FIELDS.split(), np.mean(pair, axis=0), strict=True))
    for name, reduction in (("mid", np.max), ("lcenter", np.max), ("rcenter", np.min),
                            ("lpeak", np.min), ("rpeak", np.min)):
        out[name] = reduction(np.array(pair)[:, FIELDS.split().index(name)], axis=0)
    return out, np.mean(reference, axis=0)[[FIELDS.split().index(k) for k in ("transfer","flux")]]


def main():
    evolve = coupling.compile_solver()
    coupling.control(evolve)
    profiles_by_w = {w: profiles.at_frequency(w, h=.0625, width=128)
                     for w in (.978, .979, .980, .984)}
    forecasts = {k: predict(k, profiles_by_w) for k in cases()}
    old = read_old()
    new = [k for k in forecasts if k[0] == "new"]
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        measured = dict(zip(new, pool.map(lambda k: simulate(k, profiles_by_w, evolve), new), strict=True))
    with (HERE/"starts.csv").open("w", newline="") as a, (HERE/"history.csv").open("w", newline="") as b:
        starts, history = (csv.writer(f, lineterminator="\n") for f in (a,b))
        starts.writerow(START.split())
        history.writerow(HISTORY.split())
        for i, (key, (left, right, q, e)) in enumerate(forecasts.items()):
            starts.writerow((i, *key, left, right, q, e))
            source, h, dt, radius, width, distance, wl, wr, angle = key
            if source == "old":
                table, singles = old_means(key, old)
            else:
                table = measured[key]
                singles = np.zeros((2, len(table["time"])))
                if wl and wr:
                    for first, second in ((wl,0), (0,wr)):
                        base = measured[source,h,dt,radius,width,distance,first,second,0]
                        singles += np.array([base["transfer"], base["flux"]])
            step = dt*(left-right)
            n = np.rint(table["time"]/dt)
            integral = dt*np.sin(n*step/2)*np.sin((n-1)*step/2-angle*pi/2)/sin(step/2)
            for row in zip(*(table[k] for k in FIELDS.split()), *singles, q*integral, e*integral, strict=True):
                if source != "old" or row[0]*(left-right) <= 2*pi:
                    history.writerow((i, *[f"{x:.14g}" for x in row]))


if __name__ == "__main__":
    main()
