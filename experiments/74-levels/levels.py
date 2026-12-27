"""Look for a record of contractions in instantaneous fields. Run python run.py 74."""
import csv
from concurrent.futures import ThreadPoolExecutor
from math import pi, sqrt
import os

import numpy as np

import profiles
import radial


HERE = profiles.HERE
BLOCKS = ("fit", "new", "shape", "middle", "fine")
W = (.984, .986, .988)
HELD = (.985, .987)
TIMES = np.arange(1100, 5001, 100)
RADII = np.r_[1, 3, 6, 10, 15, 21, 28, 37, 48:217:24]
FIELDS = ("core", "outer", "stairs", "decay", "circle")
TRIAL = "id block h dt w push b q0 energy error restart"
SERIES = "id t q12 absorbed"
STATE = ("id t count short progress "+" ".join(FIELDS)+" "
         +" ".join(f"{field}{r}" for r in RADII for field in ("u", "x", "y")))
SCORE = ("source block rule groups silhouette together apart matched_same matched_diff "
         "same_rate diff_rate exact mae loss_mae")


def cases():
    for name in BLOCKS:
        h = .125 if name == "fine" else .25
        for w in W if name in ("fit", "shape") else HELD:
            for k in ((.0004, .0016) if name in ("fit", "new") else (.0008,)):
                for sign in (-1, 1):
                    yield name, h, .4*h, w, k*sign, 64 if name == "shape" else 100


def run(step, case, profile):
    block, h, dt, w, push, b = case
    r, u, v, _ = profile
    state = r, u, v, w, w*sqrt(1-(w*dt/2)**2)
    cur, old, energy = radial.start(state, dt, push, pattern=r*r/(b+r*r))
    gamma = .6*(np.maximum(r-240, 0)/80)**4
    sink = np.zeros(1)
    stride = round(2/dt)
    j12 = round(12/h)
    sample = (RADII/h).astype(int)
    data, snapshots = [], []
    error, restart = 0., None
    copy = None
    for t in range(0, 5201, 2):
        if t:
            cur, old = radial.evolve(step, cur, old, h, dt, stride, gamma, sink)
        q = (4*pi*h/dt)*(old[1]*cur[2]-old[2]*cur[1])
        if t == 0:
            q0 = q.sum()
        absorbed = 4*pi*h*sink[0]
        error = max(error, abs(q.sum()+absorbed-q0)/q0)
        data.append((q[:j12].sum()+q[j12]/2, absorbed))
        if t % 100 == 0 and TIMES[0] <= t <= TIMES[-1]:
            field, x, y = cur[:, sample]/RADII
            z = x+1j*y
            assert abs(z[0]) > .05
            z *= z[0].conj()/abs(z[0])
            z[0] = z[0].real
            snapshots.append(np.stack((1+field, z.real, z.imag), axis=1).ravel())
        if t == 2500 and block == "middle" and w == .985 and push > 0:
            copy = cur.copy(), old.copy()
    if copy is not None:
        a, b = radial.evolve(step, *copy, h, dt, round(2700/dt), gamma, np.zeros(1))
        restart = max(abs(a-cur).max(), abs(b-old).max())
        assert restart == 0.
    assert error < 1e-7 and np.isfinite(data).all() and np.isfinite(snapshots).all()
    print("Measured", case, flush=True)
    return (q0, energy, error, restart), np.array(data), np.array(snapshots)


def peaks(signal, width):
    filt = np.hanning(width+1)
    y = np.convolve(signal, filt/filt.sum(), mode="valid")
    i = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]))+1
    left, right = y[i-1]-y[i], y[i+1]-y[i]
    t = 2*i+width+(left-right)/(left+right)
    return t[(t > 1000) & (t <= 5000)]


def synthetic(n):
    rng = np.random.default_rng(74)
    times = np.arange(1500, 4501, 500)+rng.uniform(-220, 220, (n, 7))
    s = np.concatenate([np.interp(TIMES, np.r_[1000, row, 5000], np.arange(9)) for row in times])
    count = np.concatenate([np.searchsorted(row, TIMES, side="right") for row in times])
    circle = .03*np.column_stack((np.cos(2*pi*s), np.sin(2*pi*s)))
    return s, count, (np.c_[count, circle], np.c_[8*np.exp(-s/4), circle], circle)


def distances(a, b):
    # Direct differences also resolve small changes on top of the steady field.
    return np.sqrt(sum((x[:, None]-y)**2 for x, y in zip(a.T, b.T, strict=True)))


def levels(x, fit):
    a = x[fit]
    d = distances(a, a)
    far = np.argmax(((a-a.mean(axis=0))**2).sum(axis=1))
    seeds = [far]
    history = []
    for k in range(2, 17):
        seeds.append(np.argmax(d[:, seeds].min(axis=1)))
        centers = a[seeds]
        labels = None
        for _ in range(500):
            assignment = distances(a, centers).argmin(axis=1)
            if np.array_equal(assignment, labels):
                break
            labels = assignment
            assert len(np.unique(labels)) == k
            centers = np.array([a[labels == j].mean(axis=0) for j in range(k)])
        else:
            raise ArithmeticError("Centers did not converge")
        n = np.bincount(labels)
        means = np.column_stack([d[:, labels == j].mean(axis=1) for j in range(k)])
        idx = np.arange(len(a)), labels
        own = means[idx]*n[labels]/np.maximum(n[labels]-1, 1)
        means[idx] = np.inf
        other = means.min(axis=1)
        score = (other-own)/np.maximum(own, other)
        score[n[labels] == 1] = 0.
        history.append((score.mean(), k, centers))
    quality, k, centers = max(history, key=lambda row: row[0])
    return k, quality, distances(x, centers).argmin(axis=1)


def pairs(ids, t, count, group):
    i, j = np.triu_indices(len(ids), 1)
    distinct = ids[i] != ids[j]
    matched = distinct & (ids[i]//2 == ids[j]//2) & (t[i] == t[j])
    same = count[i] == count[j]
    agree = (group[i] == group[j]) == same

    def rate(mask):
        return agree[mask].mean() if mask.any() else None

    return (rate(distinct & same), rate(distinct & ~same),
            (matched & same).sum(), (matched & ~same).sum(),
            rate(matched & same), rate(matched & ~same))


def evaluate(keys, rows, write):
    ids = np.repeat(np.arange(len(keys)), len(TIMES))
    t = np.tile(TIMES, len(keys))
    block = np.array([key[0] for key in keys])[ids]
    w = np.array([key[3] for key in keys])[ids]
    train = block == "fit"
    field = np.concatenate([r[2] for r in rows])
    progress, artificial, signals = synthetic(len(keys))
    inputs = (field[:, :24], field[:, 24:], *signals)
    grouping = {name: levels(x, train) for name, x in zip(FIELDS, inputs, strict=True)}

    # The field assignments are now fixed. No event times entered the fit.
    readings = np.stack([r[1] for r in rows])
    lost = readings[ids, t//2, 1]/np.array([r[0][0] for r in rows])[ids]
    events = [peaks(q, 80) for q in readings[:, :, 0]]
    rates = np.repeat([1/np.diff(times).mean() for times in events], len(TIMES))
    count = np.concatenate([np.searchsorted(x, TIMES, side="right") for x in events])
    short = np.concatenate([np.searchsorted(peaks(q, 48), TIMES, side="right")
                            for q in readings[:, :, 0]])
    assert np.isfinite(rates).all()
    scaled = (t-1000)*np.polyval(np.polyfit(w[train], rates[train], 1), w)
    groups = np.stack([v[2] for v in grouping.values()], axis=1)
    for i in range(len(ids)):
        write("states", ids[i], t[i], count[i], short[i], progress[i], *groups[i], *field[i])

    def report(name, rule, truth, guess, loss, cluster=None):
        for name_block in BLOCKS[1:]:
            mask = block == name_block
            pair = (None,)*8
            if cluster is not None:
                k, quality, assignment = cluster
                pair = (k, quality, *pairs(ids[mask], t[mask], truth[mask], assignment[mask]))
            error = abs(guess[mask]-truth[mask])
            write("scores", name, name_block, rule, *pair, (error == 0).mean(), error.mean(),
                  abs(loss[mask]-lost[mask]).mean() if loss is not None else None)

    for name, (k, quality, assignment) in grouping.items():
        physical = name in ("core", "outer")
        truth = count if physical else artificial
        mode, median = [], []
        for j in range(k):
            mask = train & (assignment == j)
            mode.append(np.bincount(truth[mask]).argmax())
            median.append(np.median(lost[mask]))
        report(name, "levels", truth, np.array(mode)[assignment],
               np.array(median)[assignment] if physical else None, grouping[name])
    for name, x in (("core", inputs[0]), ("outer", inputs[1]), ("clock", t[:, None]),
                    ("scaled", scaled[:, None]), ("loss", lost[:, None])):
        d = distances(x, x[train])
        # At an intermediate w the fitted straight line can give an exact
        # midpoint. Use the first fit example even under small roundoff.
        nearest = ((d <= d.min(axis=1)[:, None]+1e-10).argmax(axis=1)
                   if name == "scaled" else d.argmin(axis=1))
        report(name, "nearest", count, count[train][nearest],
               None if name == "loss" else lost[train][nearest])
    report("baseline", "constant", count, np.full_like(count, np.bincount(count[train]).argmax()),
           np.full_like(lost, np.median(lost[train])))


def main():
    from contextlib import ExitStack

    step = radial.compile_radial()
    radial.controls(step)
    keys = list(cases())
    prepared = {(w, h): profiles.at_frequency(w, h, 320)
                for w, h in sorted({(k[3], k[1]) for k in keys})}
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
        rows = list(pool.map(lambda k: run(step, k, prepared[k[3], k[1]]), keys))
    with ExitStack() as stack:
        files = {}

        def write(name, *values):
            files[name].writerow(values)

        for name, columns in zip(("trials", "series", "states", "scores"),
                                 (TRIAL, SERIES, STATE, SCORE), strict=True):
            files[name] = csv.writer(stack.enter_context((HERE/(name+".csv")).open("w", newline="")),
                                     lineterminator="\n")
            write(name, *columns.split())
        for i, (key, (summary, history, _)) in enumerate(zip(keys, rows, strict=True)):
            write("trials", i, *key, *summary)
            for j, (q12, absorbed) in enumerate(history):
                write("series", i, 2*j, q12, absorbed)
        evaluate(keys, rows, write)


if __name__ == "__main__":
    main()
