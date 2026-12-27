"""Independent replay and forecast ledger for the 72-block launch."""
import argparse
import csv
from math import ceil, cosh, exp, isclose, pi, sin, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
L = 8*pi
TIMES = (.5, 1, 2, 4, 8, 12, 16, 20, 24)


def load(name, previous=False):
    if previous:
        path = HERE/("trials160.csv" if name == "trials" else "masks.csv")
        if not path.exists():
            path = HERE.parent/"160-binary"/(name+".csv")
    else:
        path = HERE/(name+".csv")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def close(row, field, value, tol=3e-9):
    read = float(row[field])
    assert isclose(read, value, rel_tol=0, abs_tol=tol), (row, field, value)


def variants():
    for q in (8, 16, 32, 64, 128, 256):
        for r in (0, 4):
            for m in ("DC" if q == 256 else "CZDTFVA"):
                yield r, q, m, 0, 0
            if q in (64, 128):
                for k in (2, 36, 72, 144):
                    yield r, q, "C", 0, k
        if q in (64, 128):
            for m in "DC":
                for r in range(1, 8):
                    if r != 4:
                        yield r, q, m, 0, 0
                for s in range(1, 4):
                    yield 0, q, m, s, 0


def marks(s):
    cumulative = [int(s/4+2*j/9+72/(27*pi)*(4*sin(pi*j/72)**2+sin(pi*j/36)**2))
                  for j in range(72)]
    x = np.diff(cumulative+[16])
    assert set(x) == {0, 1} and x.sum() == 16 and not np.dot(x, np.roll(x, 1))
    return x


def pulse(t, r):
    x = r/8
    if x:
        t = np.where(t < x, t/x, (t-x)/(1-x))
    y = 2*np.minimum(t, 1-t)
    return 10*y**3-15*y**4+6*y**5


def nodal(b, q, r, offset=.5):
    return (27*np.outer(b, pulse((np.arange(q)+offset)/q, r))-3).ravel()


def half_cells(b, q, r):
    # Three-point Gauss integrates each polynomial piece exactly.
    h = L/(2*72*q)
    weights = [5/18, 4/9, 5/18]
    return h*sum(w*nodal(b, 2*q, r, .5+i*sqrt(.15))
                 for i, w in zip((-1, 0, 1), weights, strict=True))


def input_data(key):
    r, q, m, s, k = key
    b = marks(s)
    if m == "A":
        v = (72*q/L)*half_cells(b, q, r).reshape(-1, 2).sum(axis=1)
    else:
        v = nodal(b, q, r, 0 if m == "V" else .5)
    if k:
        freq = np.fft.fftfreq(len(v))*len(v)
        correction = np.fft.fft(nodal(b, q, 4-r)-v)
        correction[abs(freq) > k+.5] = 0
        v += np.fft.ifft(correction).real
    a = np.arange(len(v))*2*pi/len(v)
    first, second = (np.mean(v*np.exp(-1j*j*a)) for j in (1, 2))
    cubic = (first*first*second.conjugate()).imag
    if m in {"D", "Z"}:
        mean, energy = 0., L/2*729*(2/9*181/462-1/81)
    else:
        mean, energy = np.mean(v), np.dot(v, v)*L/(2*len(v))
    return b, v, mean, energy, cubic


def free_wave(b, q, r):
    # Integral of the launch in units of blocks, before recentering.
    start = np.concatenate(([0.], np.cumsum(b[:-1])/2))
    grid = (np.arange(q)+.5)/q

    def stretched(t):
        p = np.minimum(t, 1-t)
        y = p**4*(20-48*p+32*p*p)
        return np.where(t > .5, .5-y, y)

    def primitive(offset):
        # Complete periods are shifts by a whole number of blocks.
        base = int(np.floor(offset))
        z = grid+(offset-base)
        t = z % 1
        x = r/8
        y = stretched(t) if not r else np.where(
            t < x, x*stretched(t/x), x/2+(1-x)*stretched((t-x)/(1-x)))
        a = 27*(start[:, None]+np.outer(b, y))-3*(np.arange(72)[:, None]+t)
        shift = base*q
        cut = z.searchsorted(1.)
        a[:, cut:] = np.roll(a[:, cut:], -1, axis=0)
        return np.roll(a.ravel(), -shift)

    def value(time):
        p = time*72/L
        return 1j*np.exp(-time/4)*(L/144)*(primitive(p)-primitive(-p))

    return value


def characteristic(b, q, r):
    # Evolve exp(t/4) u on the two alternating lattices.
    dt = L/(144*q)
    cells = half_cells(b, q, r)
    areas = np.roll(cells, -1).reshape(-1, 2).sum(axis=1)
    old = np.ones(72*q, complex)
    now = exp(dt/4)+.5j*areas
    coef = 2*cosh(dt/4)
    for tick in range(1, 2*ceil(12/dt)):
        t = tick*dt
        middle = (now+np.roll(now, 1 if tick % 2 else -1))/2
        source = (1-abs(middle)**2*exp(-t/2))*middle
        future = coef*middle-old+dt*dt*source
        if tick % 2:
            if t+dt >= 24:
                f = (24-(t-dt))/(2*dt)
                yield (1-f)*old*exp(-(t-dt)/4)+f*future*exp(-(t+dt)/4)
            else:
                yield exp(-(t+dt)/4)*future
        old, now = now, future


def steps(key):
    _, q, m, *_ = key
    h = L/(72*q)
    if m == "D":
        return ceil(24/h), h
    count = ceil(48/h)
    if m == "T":
        count *= 2
    return count, 24/count


def evolution(b, v, key):
    r, q, m, *_ = key
    if m == "D":
        yield from characteristic(b, q, r)
        return
    count, d = steps(key)
    h = L/len(v)
    beta = d/4
    if m == "Z":
        transport = free_wave(b, q, r)
        w = np.zeros(len(v), complex)
        diff = np.zeros_like(w)
        fast = np.zeros_like(w)
    else:
        w = np.ones(len(v), complex)
        diff = 1j*d*(1+beta)*v
    for i in range(count):
        neighbors = np.roll(w, 1)+np.roll(w, -1)
        if m == "F":
            lap = (16*neighbors-30*w-np.roll(w, 2)-np.roll(w, -2))/12
        else:
            lap = neighbors-2*w
        u = 1+w+fast if m == "Z" else w
        force = u-u*(u.real**2+u.imag**2)
        if m == "Z":
            force += fast/16
        diff = ((1-beta)*diff+d*d*(lap/(h*h)+force))/(1+beta)
        w = w+diff
        if m == "Z":
            fast = transport((i+1)*d)
            yield w+1+fast
        else:
            yield w


def clearance(u):
    # Test projected feet in the open segments and all vertices.
    p = np.roll(u, 1)
    d = u-p
    use = ((p.conj()*d).real < 0) & ((u.conj()*d).real > 0)
    return min(abs(u).min(), (abs((p[use].conj()*d[use]).imag)/abs(d[use])).min(initial=np.inf))


def replay(b, v, key, record, events):
    _, q, m, *_ = key
    count, dt = steps(key)
    old = np.ones_like(v, dtype=complex)
    t0, prev, saved, jumps = 0, 0, [], 0
    j = np.arange(0, len(v), q//8)
    for i, u in enumerate(evolution(b, v, key), 1):
        t = min(24., i*dt)
        if i == count:
            t = 24.
        turn = np.angle(u*np.roll(u, 1).conjugate()).sum()/(2*pi)
        assert abs(turn-round(turn)) < 1e-8, (key, i, turn)
        turn = round(turn)
        if turn != prev:
            event = events[jumps]
            assert (int(event["layer"]), int(event["after"])) == (i, turn), (key, event, i, turn)
            close(event, "left_radius", clearance(old), 3e-6)
            close(event, "right_radius", clearance(u), 3e-6)
            jumps += 1
        if len(saved) < len(TIMES) and t >= TIMES[len(saved)]:
            grid = (t-TIMES[len(saved)])/(t-t0)*old+(TIMES[len(saved)]-t0)/(t-t0)*u
            saved.append(grid[j] if m == "V" else (grid[j-1]+grid[j])*.5)
        old, t0, prev = u, t, turn
    assert i == count and jumps == len(events) and len(saved) == len(TIMES)
    close(record, "radius", clearance(old), 3e-6)
    return np.array(saved)


def checks(full):
    records = load("trials")
    keys = [(int(a["eighth"]), int(a["q"]), a["method"], int(a["quarter"]), int(a["band"]))
            for a in records]
    assert len(keys) == len(set(keys)) == 126 and set(keys) == set(variants())
    assert [r["forward"] for r in load("masks", True) if r["case"] == "156" and r["N"] == "72"] == [
        "".join(map(str, marks(0)))]
    indexed = dict(zip(keys, records, strict=True))
    events = [[] for _ in records]
    for event in load("events"):
        pos = int(event["id"])-1
        assert 0 <= pos < len(keys)
        events[pos].append(event)
    fields = {}
    for i, (key, row) in enumerate(indexed.items()):
        assert int(row["id"]) == i+1
        b, v, mean, energy, cubic = input_data(key)
        count, dt = steps(key)
        assert count == int(row["layers"])
        close(row, "mean", mean)
        close(row, "initial", energy)
        close(row, "cubic", cubic)
        assert len(events[i]) == int(row["changes"])
        layer = winding = 0
        for evt in events[i]:
            tick = int(evt["layer"])
            assert layer < tick <= count
            close(evt, "start", (tick-1)*dt)
            close(evt, "stop", min(tick*dt, 24))
            assert winding == int(evt["before"]) and winding != int(evt["after"])
            assert min(float(evt["left_radius"]), float(evt["right_radius"])) >= 0
            layer, winding = tick, int(evt["after"])
        assert int(row["winding"]) == winding and float(row["radius"]) >= 0
        if full:
            print("171 replay", i+1, key, flush=True)
            fields[key] = replay(b, v, key, row, events[i])

    original = [r for r in load("trials", True) if (r["case"], r["N"], r["label"]) == ("156", "72", "forward")]
    assert len(original) == 2
    for orig in original:
        m = int(orig["M"])
        row = indexed[4*(m-1), 8*m, "C", 0, 0]
        assert int(orig["steps"]) == int(row["layers"])
        for item in ("initial", "radius", "winding"):
            close(row, item, float(orig[item]), 1e-7)

    scores = {}
    for a in load("samples"):
        pos = int(a["id"])-1
        assert 0 <= pos < len(keys)
        key = keys[pos]
        t = float(a["time"])
        j = TIMES.index(t)
        r = key[0]
        anchor = r, 256 if r in (0, 4) else 128, "D", 0, 0
        assert a["reference"] == indexed[anchor]["id"]
        assert 0 <= float(a["rms"]) <= float(a["maximum"])+1e-12 and float(a["radius"]) >= 0
        if key == anchor:
            assert float(a["maximum"]) == 0
        if full:
            error = fields[key][j]-fields[anchor][j]
            close(a, "maximum", abs(error).max(), 6e-6)
            close(a, "rms", np.linalg.norm(error)/24, 6e-6)
            close(a, "radius", abs(fields[key][j]).min(), 3e-6)
        assert (key, t) not in scores
        scores[key, t] = float(a["maximum"])
    assert len(scores) == 126*9

    changed = load("interventions")
    expected = [i+1 for i, key in enumerate(keys) if any(key[-2:])]
    assert sorted(int(a["id"]) for a in changed) == expected and len(expected) == 28
    for a in changed:
        key = keys[int(a["id"])-1]
        _, q, m, *_ = key
        for col in ("mean", "initial", "cubic"):
            close(a, col, float(indexed[key][col]))
        for r, col in ((0, "to_single"), (4, "to_double")):
            assert float(a[col]) >= 0
            if full:
                close(a, col, np.max(abs(fields[key][-1]-fields[r, q, m, 0, 0][-1])), 6e-6)
    return indexed, scores


def details(table, scores):
    def w(r, q, m, s=0, k=0):
        return int(table[r, q, m, s, k]["winding"])

    def report(label, data, hit):
        print("hit" if hit else "MISS", label, data)

    rep = (w(0, 8, "C"), w(4, 16, "C"))
    report("replication", rep, rep == (0, -1))
    for r in (0, 4):
        high = [w(r, q, m) for q in (128, 256) for m in "CD"]
        report(f"{r}/8 C D at 128 256", high, set(high) == {-1})
        fine = scores[(r, 256, "C", 0, 0), 24]
        report(f"{r}/8 terminal agreement", fine, fine < .05)
        for m in "CD":
            for t in (2, 24):
                diff = [scores[(r, q, m, 0, 0), t] for q in (64, 128)]
                report(f"{r}/8 {m} at {t}", diff, diff[1] < diff[0])
    coarse = [w(0, 8, m) for m in "TZD"]
    report("coarse T Z D", coarse, coarse == [0, -1, -1])
    early = [sum(scores[(0, 8, m, 0, 0), t] for t in TIMES[:3]) for m in "CZD"]
    report("early C Z D", early, max(early[1:]) < early[0])
    other = [(w(r, 128, "C"), w(r, 128, "D")) for r in range(8) if r % 4]
    report("unequal splits", other, set(other) == {(-1, -1)})
    shifts = [[w(0, q, m, s) for q in (64, 128) for m in "CD"] for s in range(4)]
    report("rounding", shifts, any(len(set(a)) == 1 and all(x != a[0] for x in shifts[0])
                                   for a in shifts[1:]))
    hybrids = [(w(r, q, "C"), w(r, q, "C", k=2)) for r in (0, 4) for q in (64, 128)]
    report("two harmonics", hybrids, all(x == y for x, y in hybrids))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    result = checks(args.replay)
    if args.details:
        details(*result)
    print("171", "full replay" if args.replay else "conditional audit", "passed")
