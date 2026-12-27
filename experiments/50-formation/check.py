"""Reconstruct charge, energy and every allowed path through the saved faces."""
from collections import defaultdict, namedtuple
import csv
from math import dist, fsum, hypot, isclose, isfinite, pi, sqrt
from pathlib import Path
import sys

import numpy as np

import detector


HERE = Path(__file__).resolve().parent
BASE = (1, 32, .25, 24)
FINE = (2/3, 32, 1/6, 24)
WIDE = (1, 40, .25, 32)
SHEARS = (-1, 0, 1)
KEY = "h width dt inner mode seed shear kick"
TABLES = {
    "starts": "jump q0 jz_q half0 energy0 delta_half",
    "history": ("time after q sink work defect half error peak x y z q8 core shell local "
                "faces small best_small large best_large bound"),
    "turns": "time after x y z nx ny nz strength q8 peak core shell local",
}
OPTIONAL = {"starts": {"jump"}, "turns": {"q8", "peak", "core", "shell"}, "history": set()}
Chain = namedtuple("Chain", "first last samples multiple survives")


def cases():
    for s in SHEARS:
        for seed in range(1, 5):
            yield *BASE, "noisy", seed, s, 1
        for grid in (FINE, WIDE):
            yield *grid, "noisy", 1, s, 1
        yield *BASE, "noisy", 1, s, 0
        yield *BASE, "free", 1, s, 1
    for mode in ("flat", "prepared"):
        yield *BASE, mode, 0, 0, 1


def read(folder, name):
    with (folder/(name+".csv")).open() as file:
        rows = csv.reader(file)
        columns = (KEY+" "+TABLES[name]).split()
        assert next(rows) == columns
        for line in rows:
            r = {k: v if k == "mode" else float(v) if v else None
                 for k, v in zip(columns, line, strict=True)}
            assert all(isfinite(v) for k, v in r.items() if k != "mode" and v is not None)
            assert all(v is not None or k in OPTIONAL[name] for k, v in r.items())
            yield tuple(r[k] for k in KEY.split()), r


def check_launch(r):
    """Compute charge and energy from the rotating medium, Jz from phase differences."""
    h, dt, seed = r["h"], r["dt"], r["seed"]
    g, w = 4.5, .85
    rate = w*sqrt(1-(w*dt/2)**2)
    # Only the support and the bonds to its vacuum neighbors contribute.
    edges = (14, 10, 12)
    sizes = [round((a+8)/h) for a in edges]
    x, y, z = np.ix_(*[(np.arange(-n, n)+.5)*h for n in sizes])
    amp = sqrt((1-w*w)/(g*g-16))
    for a, c in zip(edges, (x, y, z)):
        amp = amp*np.cos((pi/16)*np.maximum(abs(c)-a, 0))**2
    phase = .017*r["shear"]*x*y+0*z
    if seed:
        rng = np.random.default_rng(int(seed))

        def field():
            waves = np.zeros_like(phase)
            for _ in range(12):
                p = rng.normal(size=3)
                k = rng.uniform(.18, .42)/hypot(*p)
                waves += np.sin(k*(x*p[0]+y*p[1]+z*p[2])+rng.uniform(0, 2*pi))
            return waves/sqrt(6)

        amp *= 1+.1*np.tanh(field())
        phase += .52*field()
    jump = max(abs(np.diff(phase, axis=i)).max() for i in range(3))
    assert abs(jump-r["jump"]) < 1e-11
    v = amp*np.exp(1j*phase)
    density = amp**2
    q = rate*h**3*density.sum()
    angular = (x*(v[:, :-1].conj()*v[:, 1:]).imag).sum()-(y*(v[:-1].conj()*v[1:]).imag).sum()
    assert isclose(q, r["q0"], rel_tol=1e-10)
    assert abs(angular*rate*h*h/q-r["jz_q"]) < 1e-10
    energy = .5*(1+rate**2)*density.sum()*h**3
    fields = [np.pad(v, 1)]
    if r["mode"] != "free":
        fields.append(np.pad(np.sqrt(1-g*density)-1, 1))
        energy += (16-g*g)*np.sum(density**2)*h**3/4
    energy += .5*h*sum((abs(np.diff(f, axis=i))**2).sum() for f in fields for i in range(3))
    assert isclose(energy, r["energy0"], rel_tol=1e-9)


def chain(frames, local=True):
    """Keep the earliest reachable sample for each face. Never skip a sample."""
    previous = []
    best, first, last = (0, 0), None, None
    multiple = 0
    for i, ((t, after), faces) in enumerate(frames):
        current = []
        for r in faces:
            if local and not r["local"]:
                continue
            x = (r["x"], r["y"], r["z"])
            n = (r["nx"], r["ny"], r["nz"])
            # The sign encodes circulation. Opposite directions must not link.
            parents = [j for y, m, j in previous if dist(x, y) <= 3+1e-12
                       and sum(a*b for a, b in zip(n, m)) >= .5-1e-12]
            multiple += len(parents) > 1
            j = min(parents, default=i)
            current.append((x, n, j))
            start = frames[j][0][0]
            score = t-start, i-j+1
            if score > best:
                best, first, last = score, start, t
        previous = current
    survives = any(frames[j][0][0] <= 100 for _, _, j in previous)
    return Chain(first, last, best[1], multiple, survives)


def chain_controls():
    # A greedy choice of the first continuation loses the only complete path.
    def face(x, sign=1, local=1):
        return dict(x=x, y=0, z=0, nx=sign, ny=0, nz=0, local=local)

    frames = [((t, 0), [face(0 if t <= 120 else 6)]) for t in range(100, 241, 2)]
    frames.insert(11, ((120, 1), [face(-1), face(3)]))
    assert chain(frames) == Chain(100, 240, 72, 0, True)
    for rows in ([], [face(3, -1)], [face(3.01)], [face(3, local=0)]):
        frames[11] = (120, 1), rows
        assert not chain(frames).survives
    assert chain(frames, local=False).survives


def concentration(r, within):
    values = (r["q8"], r["peak"], r["core"], r["shell"])
    if not within:
        assert values == (None,)*4 and r["local"] == 0
        return
    q, peak, core, shell = values
    assert 0 <= core <= peak and shell >= 0
    assert r["local"] == (q >= 100 and peak >= .16 and core >= 2*shell)


def check_faces(r, faces):
    h, inner = r["h"], r["inner"]
    seen = set()
    for f in faces:
        x = tuple(f[k] for k in "xyz")
        assert x not in seen
        seen.add(x)
        # On this cell-centered grid only the coordinate normal to the
        # pierced face is a half-integer in units of the spacing.
        indices = [round(2*a/h) for a in x]
        assert sum(i % 2 for i in indices) == 1
        assert all(abs(a-i*h/2) < 1e-10 for a, i in zip(x, indices))
        assert isclose(hypot(f["nx"], f["ny"], f["nz"]), 1, abs_tol=1e-10)
        assert f["strength"] >= .1
        clearance = inner-max(map(abs, x))
        assert clearance >= 6-1e-10
        concentration(f, clearance >= 12-1e-10)
    for field in ("faces", "small", "large", "bound"):
        assert r[field].is_integer() and r[field] >= 0
    assert r["faces"] >= max(r["small"], r["large"])
    assert r["large"] == len(faces) and r["bound"] == sum(f["local"] for f in faces)
    assert r["best_large"] == max((f["strength"] for f in faces), default=0)
    assert r["best_small"] >= .08 if r["small"] else r["best_small"] == 0


def check_run(start, history, turns):
    keys = [(t, 0) for t in range(0, 241, 2)]
    if start["kick"]:
        keys.insert(61, (120, 1))
    assert sorted(history) == keys and turns.keys() <= history.keys()
    initial = history[0, 0]
    q0, e0 = start["q0"], start["half0"]
    assert q0 == initial["q"] > 0 and e0 == initial["half"] > 0 and start["energy0"] > 0
    assert initial["sink"] == initial["work"] == initial["defect"] == 0
    if start["mode"] == "prepared":
        assert isclose(q0, 500) and start["jump"] is None
    else:
        assert 0 <= start["jump"] < pi/2 and initial["small"] == initial["large"] == 0
        check_launch(start)
    if not start["kick"]:
        assert start["delta_half"] == 0
    else:
        a, b = history[120, 0], history[120, 1]
        assert abs(b["half"]-a["half"]-start["delta_half"]) < 1e-10*e0
        for k in ("q", "sink", "work", "defect", "peak"):
            assert isclose(a[k], b[k], rel_tol=1e-10, abs_tol=1e-12)
    work = 0
    for stamp in keys:
        r = history[stamp]
        assert r["work"] >= work
        work = r["work"]
        if start["mode"] == "free":
            assert r["defect"] == 0
        assert abs(r["q"]+r["sink"]-q0) < 1e-9*q0
        change = start["delta_half"] if stamp >= (120, 1) else 0
        error = fsum([r["half"], work, -r["defect"], -e0, -change])
        assert abs(error) < 1e-9*e0 and abs(error-r["error"]) < 1e-11*e0
        assert max(abs(r[k]) for k in "xyz") <= r["inner"]-12
        concentration(r, True)
        check_faces(r, turns.get(stamp, []))
    frames = [(stamp, turns.get(stamp, [])) for stamp in keys]
    return chain(frames), chain(frames, local=False)


def check(folder=HERE, details=False):
    detector.controls()
    chain_controls()
    starts, histories, turns = {}, defaultdict(dict), defaultdict(lambda: defaultdict(list))
    for key, r in read(folder, "starts"):
        assert key not in starts
        starts[key] = r
    for key, r in read(folder, "history"):
        stamp = r["time"], r["after"]
        assert stamp not in histories[key]
        histories[key][stamp] = r
    for key, r in read(folder, "turns"):
        turns[key][r["time"], r["after"]].append(r)
    assert starts.keys() == histories.keys() == set(cases()) and turns.keys() <= starts.keys()
    passed = set()
    for key in cases():
        primary, loose = check_run(starts[key], histories[key], turns[key])
        if primary.survives:
            passed.add(key)
        if details:
            print(key, "localized", primary, "turns only", loose)
    for s in SHEARS:
        a, b = (histories[*BASE, "noisy", 1, s, kick] for kick in (0, 1))
        for t in range(0, 121, 2):
            assert all(a[t, 0][k] == b[t, 0][k] for k in TABLES["history"].split())
    seeds = {k[5] for k in passed if k[:5] == (*BASE, "noisy") and k[-1]}
    repeated = [s for s in SHEARS if all((*g, "noisy", 1, s, 1) in passed for g in (BASE, FINE, WIDE))]
    free = [s for s in SHEARS if (*BASE, "free", 1, s, 1) in passed]
    prepared = (*BASE, "prepared", 0, 0, 1) in passed
    verdict = "repeated" if len(seeds) >= 2 and repeated else "criterion unmet" if prepared else "inconclusive"
    print(f"50   Verified {len(starts)} runs. Prepared control {prepared}, main seeds {sorted(seeds)}, "
          f"repeated shears {repeated}, free shears {free}. Formation {verdict}.")


if __name__ == "__main__":
    check(details="--details" in sys.argv)
