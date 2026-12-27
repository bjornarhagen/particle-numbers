"""498. Recompute the independent splitting solution. Adapted from 496."""
import argparse
from collections import Counter, namedtuple
import csv
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
Row = namedtuple("Row", "m ppm j p rule k call ext peak pt gap swing mean16 "
                        "side16 space time height shift")
MENU = [(4, 0), *((m, a) for m in (3, 4, 5, 6, 7)
                   for a in (1, 3, 10, 30, 100, 300, 1000))]
CONTROLS = []


def linear(flow, step):
    """Transfer matrix of each mode including all five growing modes."""
    w = np.sqrt(np.abs(flow))
    zero = flow < 0
    assert zero.sum() == 5
    c = np.cos(w*step)
    b = np.sin(w*step)/w
    c[zero] = np.cosh(w[zero]*step)
    b[zero] = np.sinh(w[zero]*step)/w[zero]
    return c, b, -flow*b


def solve(size, rate):
    cycles, amp = np.array(MENU).T
    mode = np.arange(size)
    mode = np.minimum(mode, size-mode)
    flow = (mode*.4)**2-17/16
    length = 1/(2-2**(1/3))
    stages = []
    left = 0
    for s in (length, 1-2*length, length):
        dt = s/rate
        right = left+dt
        stages.append((dt*math.exp(-left/2)/2, *linear(flow, dt),
                       dt*math.exp(-right/2)/2))
        left = right
    assert abs(left-1/rate) < 1e-14

    angle = np.linspace(0, math.tau, size, endpoint=False)
    phi = 5*angle+amp[:, None]*np.sin(np.outer(cycles, angle))/1e6
    y = np.cos(phi)+1j*np.sin(phi)
    velocity = -y
    count = 19*rate+2
    store = np.empty((count, len(MENU), 8), dtype=complex)
    parts = np.empty((count, len(MENU), 4), dtype=complex)
    # Sum modes -2 to 2 with the real Dirichlet kernel.
    delta = np.arange(3)*math.pi/4-angle[:, None]
    weights = np.column_stack((np.ones(size), 1+2*np.cos(delta)+2*np.cos(2*delta)))
    side = np.exp(-1j*np.outer(5-cycles, angle))
    for index in range(count):
        damping = math.exp(-index/(4*rate))
        store[index] = y[:, ::size//8]*damping
        parts[index] = np.einsum("ij,jk->ik", y, weights)*(damping/size)
        if index == 0:
            lower = np.mean(y*side, axis=1)
            for ix, case in enumerate(MENU):
                d = case[1]/1e6
                if abs(lower[ix]+d/2) > 1e-14+d*d/2:
                    CONTROLS.append(("launch", size, rate, case))
        if index == 16*rate:
            sides = abs(np.mean(y*side, axis=1))*damping
        if index+1 == count:
            break
        factor = damping**2
        for first, c, b, a, last in stages:
            velocity -= first*factor*(y.real**2+y.imag**2)*y
            q = np.fft.fft(y)
            r = np.fft.fft(velocity)
            y = np.fft.ifft(c*q+b*r)
            velocity = np.fft.ifft(c*r+a*q)
            velocity -= last*factor*(y.real**2+y.imag**2)*y
    assert np.isfinite(store).all() and np.isfinite(parts).all()
    for ix, case in enumerate(MENU):
        if case[0] != 5 and np.max(abs(parts[:-1, ix, 0])) > .00001:
            CONTROLS.append(("mean", size, rate, case))
        if not case[0] % 2:
            error = store[:-1, ix, 4:7]+store[:-1, ix, :3]
            if np.max(abs(error)) > .00001:
                CONTROLS.append(("opposite", size, rate, case))
    return store.transpose(1, 0, 2).copy(), parts.transpose(1, 2, 0).copy(), sides


def readings(samples, idx):
    field, parts, _ = samples
    cell = field[idx]
    coeff = np.fft.fft(cell)
    coeff[:, [0, 1, 2, 4, 6, 7]] = 0
    band = np.fft.ifft(coeff)[:, :3].T
    spot = cell[:, :3].T
    if MENU[idx][0] == 4:
        phase = (1-1j)/math.sqrt(2)
        errors = band-(spot-phase*cell[:, 1:4].T)/2
        if np.max(abs(errors[:, :-1])) > .00001:
            CONTROLS.append(("two-site", len(cell), idx))
    signals = np.stack([spot, spot-parts[idx, 0], (spot-cell[:, 4:7].T)/2,
                        spot-parts[idx, 1:], band], axis=1)
    return signals.real**2+signals.imag**2


def extrema(samples, rate):
    # Quadratic through heights at −1,0,+1 from both offsets.
    y = samples[1:-1]
    left = samples[:-2]-y
    right = samples[2:]-y
    assert samples[0] > samples[1] and np.all(left != 0) and right[-1] != 0
    which, = np.nonzero(left*right > 0)
    a = left[which]
    b = right[which]
    assert np.all(a[::2] > 0) and np.all(a[1::2] < 0)
    x = (a-b)/(2*(a+b))
    h = np.maximum(0., y[which]-(a+b)*x*x/2)
    t = (which+1+x)/rate
    keep = t <= 19
    return np.r_[samples[0], h[keep], samples[-2]], np.r_[0., t[keep], 19.]


def decide(vertices, early):
    y, times = vertices
    winner = None
    answer = -1
    booked = 0
    if early:
        low, high = .004, .007
        cuts, = np.nonzero(y <= low)
        gap = math.inf
        end = len(y)-1
        # Between consecutive low vertices there is at most one complete rise.
        for start, stop in zip(cuts, cuts[1:]):
            peak = start+int(np.argmax(y[start:stop+1]))
            if y[peak] < high:
                continue
            booked += 1
            limit = math.exp(-math.pi*1.25*(1+.5/booked))
            gap = min(gap, abs(y[peak]-limit))
            if y[peak] < limit:
                answer = booked-1
                winner = peak
                end = stop
                break
        gap = min(gap, *(np.min(np.abs(y[:end+1]-gate)) for gate in (low, high)))
    else:
        mark = math.exp(-5*math.pi/2)
        high = y[2:-1:2]
        lows, = np.nonzero(high <= mark)
        if lows.size:
            booked = int(lows[0])
            end = winner = 2*(booked+1)
            answer = math.ceil(booked/2)
        else:
            booked = len(high)
            end = len(y)-2
        gap = np.min(np.abs(y[2:end+1:2]-mark))
    num = min(end, len(y)-2)
    swing = np.min(np.abs(np.diff(y[:num+1])))
    best = (-1., -1.) if winner is None else (y[winner], times[winner])
    data = (booked, answer, num, *best, gap, swing)
    return data, y[:end+1], times[:end+1]


def generate():
    meshes = [solve(s, r) for s, r in ((80, 288), (160, 288), (160, 576))]
    for i, (m, a) in enumerate(MENU):
        mu = abs(meshes[-1][1][i, 0, 16*576])
        side = meshes[-1][2][i]
        records = [readings(mesh, i) for mesh in meshes]
        for j in range(3):
            signals = [record[j] for record in records]
            for p, (coarse, dense, fine) in enumerate(zip(*signals)):
                space = np.max(abs(coarse-dense)[:-1])
                time = np.max(abs(dense[:-1]-fine[::2]))
                paths = [extrema(coarse, 288), extrema(dense, 288), extrema(fine, 576)]
                for rule in ("L", "E"):
                    val, y, t = decide(paths[-1], rule == "E")
                    change = shift = 0.
                    for path in paths[:2]:
                        w, z, u = decide(path, rule == "E")
                        # Types alternate min then max. Matching ext counts
                        # and lengths also check inclusion of the final sample.
                        if val[:3] != w[:3] or len(z) != len(y):
                            change = shift = -1
                            break
                        change = max(change, np.max(abs(z-y)))
                        shift = max(shift, np.max(abs(u-t)))
                    yield Row(m, a, j, p, rule, *val,
                              mu, side, space, time, change, shift)


def read(filename):
    data = []
    with (ROOT/filename).open(encoding="ascii", newline="") as f:
        table = csv.reader(f)
        assert tuple(next(table)) == Row._fields
        for line in table:
            r = Row(int(line[0]), int(line[1]), int(line[2]), int(line[3]),
                    line[4], *map(int, line[5:8]), *map(float, line[8:]))
            assert all(math.isfinite(x) for x in r[8:])
            assert min(r.gap, r.swing, r.space, r.time, r.side16, r.mean16) >= 0
            data.append(r)
    assert len(data) == 1080
    return data


def replay(record, fresh):
    assert record[:8] == fresh[:8], (record, fresh)
    for name in Row._fields[8:]:
        limit = .0001 if name in ("pt", "shift") else .000001
        assert abs(getattr(record, name)-getattr(fresh, name)) <= limit, (name, record, fresh)


def resolved(a, b):
    if a[:8] != b[:8]:
        return False
    if abs(a.pt-b.pt) > .005:
        return False
    if max(abs(a[k]-b[k]) for k in (8, 10, 11, 12, 13)) > .00001:
        return False
    for v in (a, b):
        if not (max(v.space, v.time) <= .00002 and
                0 <= v.height <= .00001 and 0 <= v.shift <= .005):
            return False
    guard = 10*max(1e-8, a.height, b.height, abs(a.peak-b.peak))
    return min(a.gap, a.swing, b.gap, b.swing) > guard


def outcome(call):
    if call is None:
        return "open"
    if call == -1:
        return "no stop"
    return "correct" if call == 5 else "wrong"


def summarize(driver, saved, current, details):
    totals = Counter()
    moves = Counter()
    failed = list(CONTROLS)
    groups = {}
    side16 = {}
    for a, b, new in zip(driver, saved, current):
        assert a[:5] == new[:5], (a, new)
        replay(b, new)
        key = b[:3]
        answer = b.call if resolved(a, b) else None
        totals[b.p, b.rule, outcome(answer)] += 1
        groups.setdefault(key, {})[b.p, b.rule] = answer
        if not b.p and b.rule == "L":
            side16[key] = min(a.side16, b.side16)
        if not b.ppm and answer != 5:
            failed.append(("pure", *b[:5]))
        if key == (5, 3, 0) and b.rule == "L" and answer != (5 if b.p else 4):
            failed.append(("original", b.p, answer))

    assert len(groups) == 108
    candidates = {4: [], 6: []}
    restored = extra = 0
    for key, answers in groups.items():
        m, a, j = key
        early, late = answers[0, "E"], answers[0, "L"]
        if early is not None and late is not None:
            extra += int(early == 5)-int(late == 5)
        if m in candidates and 0 < a <= 30 and j == 0:
            if [answers[p, "L"] for p in range(5)] == [4, 4, 4, 5, 5]:
                candidates[m].append(a)
                if side16[key] <= a/10000:
                    failed.append(("growth", key))
        if m in (3, 7) and late not in (None, 5) and answers[2, "L"] == 5:
            restored += 1
        for rule in "LE":
            raw = answers[0, rule]
            for p in range(1, 5):
                new = answers[p, rule]
                if raw is None or new is None:
                    continue
                moves[p, rule, outcome(raw), outcome(new)] += 1
                if p == 1 and m != 5 and raw != new:
                    failed.append(("mean", *key, rule))
                if p == 2 and m % 2 == 0 and raw != new:
                    failed.append(("opposite", *key, rule))

    for m, hits in candidates.items():
        if not hits:
            failed.append(("no witness", m))
    for p in (3, 4):
        if totals[p, "L", "correct"] < 95:
            failed.append(("under 95", p))
    if not restored:
        failed.append(("no pair repair at 3 or 7",))
    if extra <= 0:
        failed.append(("earlier raw", extra))
    if details:
        print("p,rule,correct,wrong,no stop,open")
        for p in range(5):
            for rule in "LE":
                print(p, rule, *(totals[p, rule, x] for x in
                                 ("correct", "wrong", "no stop", "open")), sep=",")
        print("Resolved raw-to-projected transitions")
        for key in sorted(moves):
            print(*key, moves[key])
        print("More correct raw E than L", extra, "Pair repairs m=3 or 7", restored)
        for m, hits in candidates.items():
            print("m", m, "witness amplitudes", hits)
            if hits:
                for r in saved:
                    if r[:3] == (m, min(hits), 0) and r.rule == "L":
                        print("p, call, peak, time, lower at 16", r.p, r.call, r.peak, r.pt, r.side16)
        print("Largest space and time differences",
              max(x.space for x in driver+saved), max(x.time for x in driver+saved))
    print("498 compared 1080 decisions, open", sum(
        v for k, v in totals.items() if k[-1] == "open"))
    print("B controls and comparison misses", len(failed), failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    driver = read("tests.csv")
    current = list(generate())
    assert len(current) == len(driver)
    if options.write:
        with (ROOT/"controls.csv").open("w", newline="", encoding="ascii") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(Row._fields)
            for row in current:
                out.writerow([*row[:8], *("%.13g" % x for x in row[8:])])
    summarize(driver, read("controls.csv"), current, options.details)
