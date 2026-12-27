"""Check levels, physical events, positive and negative controls, and held-out scores."""
from collections import Counter
import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
TIMES = np.arange(1100, 5001, 100)
SOURCES = ("core", "outer", "stairs", "decay", "circle")
BLOCKS = ("new", "shape", "middle", "fine")


def rows(name, schema):
    with (HERE/(name+".csv")).open() as file:
        table = csv.DictReader(file)
        assert table.fieldnames == schema.split()
        result = list(table)
    assert all(None not in r and None not in r.values() for r in result)
    return result


def events(y, half):
    ticks = np.arange(-half, half+1, 2)
    kernel = 1+np.cos(ticks*np.pi/half)
    filtered = np.correlate(y, kernel/kernel.sum(), "same")
    i = np.flatnonzero((filtered > np.roll(filtered, 1)) &
                       (filtered >= np.roll(filtered, -1)))
    i = i[(i >= 499) & (i <= 2501)]
    # Solve for the vertex of the quadratic interpolating three samples.
    slopes = (filtered[i+1]-filtered[i-1])/4
    curvature = (filtered[i+1]-2*filtered[i]+filtered[i-1])/4
    at = 2*i-slopes/curvature
    return at[(at > 1000) & (at <= 5000)]


def distances(points, refs):
    # Bound memory for the full comparison with all training examples.
    return np.vstack([np.linalg.norm(x[:, None]-refs, axis=2)
                      for x in np.array_split(points, 10)])


def regroup(x, train, labels):
    """Repeat the search using matrix sums to update the centers and score."""
    points = x[train]
    d = distances(points, points)
    first = np.argmax(np.sum((points-points.mean(axis=0))**2, axis=1))
    chosen, best = [first], -np.inf
    nearest = d[first]
    for n in range(2, 17):
        chosen.append(np.argmax(nearest))
        nearest = np.minimum(nearest, d[chosen[-1]])
        assignment = d[chosen].argmin(axis=0)
        for _ in range(500):
            onehot = np.eye(n)[assignment]
            size = onehot.sum(axis=0)
            assert size.min() > 0
            centers = (onehot.T@points)/size[:, None]
            moved = distances(points, centers).argmin(axis=1)
            if np.array_equal(assignment, moved):
                break
            assignment = moved
        else:
            raise ArithmeticError("Assignment failed to converge")
        sums = d@onehot
        a = (sums*onehot).sum(axis=1)/np.maximum(1, size[assignment]-1)
        b = np.min(np.where(onehot, np.inf, sums/size), axis=1)
        score = np.mean(np.where(size[assignment] > 1, (b-a)/np.maximum(a,b), 0))
        if score > best:
            best, winner = score, centers
    assert np.array_equal(distances(x, winner).argmin(axis=1), labels)
    return best


def rates(ids, t, truth, found):
    equal = truth[:, None] == truth
    assigned = found[:, None] == found
    other = ids[:, None] < ids
    clock = other & (t[:, None] == t) & (ids[:, None]//2 == ids//2)

    def accuracy(mask):
        return np.mean(equal[mask] == assigned[mask]) if mask.any() else None

    return (accuracy(other & equal), accuracy(other & ~equal), (clock & equal).sum(),
            (clock & ~equal).sum(), accuracy(clock & equal), accuracy(clock & ~equal))


def check():
    trials = rows("trials", "id block h dt w push b q0 energy error restart")
    settings = Counter()
    for i, row in enumerate(trials):
        assert int(row["id"]) == i and 0 <= float(row["error"]) < 1e-7
        block = row["block"]
        h, dt, w, k, b = (float(row[key]) for key in "h dt w push b".split())
        assert h == (.125 if block == "fine" else .25) and dt == .4*h
        assert b == (64 if block == "shape" else 100)
        assert w in ((.984, .986, .988) if block in ("fit","shape") else (.985, .987))
        assert abs(k) in ((.0004, .0016) if block in ("fit", "new") else (.0008,))
        settings[block, w, k] += 1
        assert float(row["energy"]) > 0 and float(row["q0"]) > 0
        if i % 2:
            prev = trials[i-1]
            assert all(prev[s] == row[s] for s in ("block", "w", "b", "h", "dt"))
            assert float(prev["push"]) == -k < 0
            for s in ("energy", "q0"):
                assert abs(float(row[s])-float(prev[s])) < 1e-10
        if (block, w, k) == ("middle", .985, .0008):
            assert float(row["restart"]) == 0
            restart = i
        else:
            assert not row["restart"]
    assert len(trials) == len(settings) == 34
    with (HERE/"series.csv").open() as file:
        assert file.readline().strip() == "id,t,q12,absorbed"
        y = np.loadtxt(file, delimiter=",").reshape((34, 2601, 4))
    assert np.isfinite(y).all() and not np.any(y[:, 0, 3])
    assert (y[:, :, 0] == np.arange(34)[:, None]).all()
    assert (y[:, :, 1] == np.arange(0, 5201, 2)).all()
    radii = [1, 3, 6, 10, 15, 21, 28, 37, *range(48, 217, 24)]
    with (HERE/"states.csv").open() as file:
        assert file.readline().strip().split(",") == [
            "id", "t", "count", "short", "progress", *SOURCES,
            *(f"{s}{r}" for r in radii for s in "uxy")]
        x = np.loadtxt(file, delimiter=",")
    assert np.isfinite(x).all() and x.shape == (1360, 58)
    ids, t = np.repeat(np.arange(34), 40), np.tile(TIMES, 34)
    assert np.array_equal(x[:, :2], np.c_[ids, t])
    assert np.all(x[:, 11] > .05) and not x[:, 12].any()
    loss = y[ids, t//2, 3]/np.array([float(row["q0"]) for row in trials])[ids]
    for j, half in enumerate((80, 48)):
        ev = [events(s, half) for s in y[:, :, 2]]
        labels = np.concatenate([(TIMES[:, None] >= p).sum(axis=1) for p in ev])
        assert np.array_equal(x[:, 2+j], labels)
        if not j:
            count = labels
            frequency = np.repeat([(len(p)-1)/(p[-1]-p[0]) for p in ev], 40)
            assert np.sum(ev[restart] <= 2500) >= 1
    progress = x[:, 4]
    jumps = np.arange(1500, 4501, 500)+np.random.default_rng(74).uniform(-220,220,(34,7))
    expected = np.concatenate([np.interp(TIMES, [1000, *r, 5000], np.arange(9)) for r in jumps])
    assert np.allclose(expected, progress, atol=1e-12, rtol=0.)
    steps = (jumps[ids] <= t[:, None]).sum(axis=1)
    circle = .03*np.c_[np.cos(2*np.pi*progress), np.sin(2*np.pi*progress)]
    inputs = (x[:, 10:34], x[:, 34:], np.c_[steps, circle],
              np.c_[8*np.exp(-progress/4), circle], circle)
    block = np.array([row["block"] for row in trials])[ids]
    w = np.array([float(row["w"]) for row in trials])[ids]
    fit = block == "fit"
    centered = w-.986
    slope = (centered[fit]@frequency[fit])/(centered[fit]@centered[fit])
    scaled = (t-1000)*(frequency[fit].mean()+slope*centered)
    results = rows("scores", "source block rule groups silhouette together apart matched_same "
                   "matched_diff same_rate diff_rate exact mae loss_mae")
    scores = {(r["source"], r["block"], r["rule"]): r for r in results}
    assert len(results) == len(scores) == 44

    def validate(name, rule, target, guess, predicted_loss=None, group=None):
        for cohort in BLOCKS:
            m = block == cohort
            pair = (None,)*8
            if group is not None:
                n, quality, found = group
                pair = (n, quality, *rates(ids[m], t[m], target[m], found[m]))
            err = abs(guess[m]-target[m])
            lost = None if predicted_loss is None else abs(loss[m]-predicted_loss[m]).mean()
            record = list(scores[name, cohort, rule].values())[3:]
            for j, (value, want) in enumerate(zip(record, (*pair, (err == 0).mean(), err.mean(), lost),
                                                  strict=True)):
                if want is None:
                    assert not value
                else:
                    assert abs(float(value)-want) < (1e-16 if j == 10 else 1e-11), (name, cohort, rule)

    for j, (name, field) in enumerate(zip(SOURCES, inputs, strict=True)):
        group = x[:, 5+j].astype(int)
        assert np.array_equal(x[:, 5+j], group)
        quality = regroup(field, fit, group)
        n = len(set(group))
        target = count if j < 2 else steps
        mode, median = np.zeros(n), np.zeros(n)
        for k in range(n):
            idx = fit & (group == k)
            mode[k] = np.bincount(target[idx]).argmax()
            median[k] = np.median(loss[idx])
        validate(name, "levels", target, mode[group], median[group] if j < 2 else None,
                 (n, quality, group))
        if name == "stairs":
            assert n == 8 and quality > .6 and np.array_equal(mode[group], target)
            for cohort in BLOCKS:
                row = scores[name, cohort, "levels"]
                assert all(float(row[col]) == 1 for col in ("together", "apart", "same_rate", "diff_rate"))
    for name, field in zip(("core", "outer", "clock", "scaled", "loss"),
                           (*inputs[:2], t[:, None], scaled[:, None], loss[:, None]), strict=True):
        d = distances(field, field[fit])
        if name == "scaled":
            d[d <= d.min(axis=1, keepdims=True)+1e-10] = 0
        neighbor = d.argmin(axis=1)
        validate(name, "nearest", count, count[fit][neighbor],
                 loss[fit][neighbor] if name != "loss" else None)
    validate("baseline", "constant", count, np.full(len(ids), np.bincount(count[fit]).argmax()),
             np.full(len(ids), np.median(loss[fit])))
    print(f"74   Checked 34 launches, 1360 snapshots and all 44 scores. "
          f"Peak counts agree in {(x[:, 2] == x[:, 3]).sum()} readings.")


if __name__ == "__main__":
    check()
