"""496. Recompute the second solver and compare both sets of decisions."""
import argparse
from collections import Counter, namedtuple
import csv
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
Row = namedtuple("Row", "n ppm j p rule s k call ext peak pt gap swing mean16 "
                        "diff space time height shift")
AMPS = (0, .1, -.1, 1, -1, 3, -3, 10, -10, 30, -30, 100, -100)
MENU = [(n, a) for n in (5, 6, 7, 8, 10, 12) for a in AMPS]
CONTROLS = []


def probe(n, ppm, j):
    theta = math.tau*j/(12*n)

    def phase(x):
        return n*x+ppm*math.sin(n*x)/1000000

    for level in range(1, n+1):
        distance = 2*abs(math.sin((phase(theta+math.tau/2**level)-phase(theta))/2))
        if distance > 1:
            if level != (n & -n).bit_length():
                CONTROLS.append(("probe", n, ppm, j))
            return level
    raise AssertionError("No partner found")


def linear(flow, step):
    """Transfer matrix of each mode including the growing spatial mean."""
    w = np.sqrt(np.abs(flow))
    zero = flow < 0
    assert np.all(zero[:, 0]) and not zero[:, 1:].any()
    c = np.cos(w*step)
    b = np.sin(w*step)/w
    c[zero] = np.cosh(w[zero]*step)
    b[zero] = np.sinh(w[zero]*step)/w[zero]
    return c, b, -flow*b


def solve(size, rate):
    turns, amp = np.array(MENU).T
    freq = 2*turns/5
    mode = np.arange(size)
    mode = np.minimum(mode, size-mode)
    flow = np.outer(freq, mode)**2-17/16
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
    phi = angle+np.outer(amp/1000000, np.sin(angle))
    y = np.cos(phi)+1j*np.sin(phi)
    velocity = -y
    count = 19*rate+2
    store = np.empty((count, len(MENU), 4), dtype=complex)
    mean = np.empty((count, len(MENU)), dtype=complex)
    for index in range(count):
        damping = math.exp(-index/(4*rate))
        store[index] = y[:, ::size//4]*damping
        mean[index] = y.sum(axis=-1)*(damping/size)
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
    assert np.isfinite(store).all() and np.isfinite(mean).all()
    for index, case in enumerate(MENU):
        d = case[1]/1e6
        if abs(mean[0, index]+d/2) > 1e-14+d*d/2:
            CONTROLS.append(("initial", size, rate, case))
        if d and abs(mean[rate*16, index]) < 100*abs(mean[0, index]):
            CONTROLS.append(("growth", size, rate, case))
    return store.transpose(1, 2, 0).copy(), mean.T.copy()


def readings(samples, idx, quarter):
    cell, mean = samples
    spot = cell[idx, quarter]
    opposite = cell[idx, quarter ^ 2]
    raw = np.stack([spot, spot-mean[idx], .5*spot-.5*opposite])
    return raw.real**2+raw.imag**2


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
    meshes = [solve(s, r) for s, r in ((20, 288), (40, 288), (40, 576))]
    for i, (n, a) in enumerate(MENU):
        other = MENU.index((n, -a))
        mu = abs(meshes[-1][1][i, 16*576])
        for q in range(4):
            s = probe(n, a, 3*q)
            signals = [readings(mesh, i, q) for mesh in meshes]
            for k, mesh in enumerate(meshes):
                flipped = readings(mesh, other, q ^ 2)
                if np.max(np.abs(signals[k][:, :-1]-flipped[:, :-1])) > .00001:
                    CONTROLS.append(("reflection", n, a, q, k))
            diff = np.max(abs(signals[-1][1, :-1]-signals[-1][2, :-1]))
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
                    yield Row(n, a, 3*q, p, rule, s, *val,
                              mu, diff, space, time, change, shift)


def read(filename):
    data = []
    with (ROOT/filename).open(encoding="ascii", newline="") as f:
        table = csv.reader(f)
        assert tuple(next(table)) == Row._fields
        for line in table:
            r = Row(int(line[0]), float(line[1]), int(line[2]), int(line[3]),
                    line[4], *map(int, line[5:9]), *map(float, line[9:]))
            assert all(math.isfinite(x) for x in r[9:])
            assert min(r.gap, r.swing, r.space, r.time, r.diff, r.mean16) >= 0
            data.append(r)
    assert len(data) == 1872
    return data


def replay(record, fresh):
    assert record[:9] == fresh[:9], (record, fresh)
    for name in Row._fields[9:]:
        limit = .0001 if name in ("pt", "shift") else .000001
        assert abs(getattr(record, name)-getattr(fresh, name)) <= limit, (name, record, fresh)


def resolved(a, b):
    if a[:9] != b[:9]:
        return False
    if abs(a.pt-b.pt) > .005:
        return False
    if max(abs(a[k]-b[k]) for k in (9, 11, 12, 13, 14)) > .00001:
        return False
    for v in (a, b):
        if not (max(v.space, v.time) <= .00002 and
                0 <= v.height <= .00001 and 0 <= v.shift <= .005):
            return False
    guard = 10*max(1e-8, a.height, b.height, abs(a.peak-b.peak))
    return min(a.gap, a.swing, b.gap, b.swing) > guard


def outcome(n, call):
    if call is None:
        return "open"
    if call == -1:
        return "no stop"
    return "correct" if call == n else "wrong"


def summarize(driver, saved, current, details):
    totals = Counter()
    moves = Counter()
    failed = list(CONTROLS)
    groups = {}
    largest = 0.
    for a, b, new in zip(driver, saved, current):
        assert a[:5] == new[:5], (a, new)
        replay(b, new)
        key = b[:3]
        answer = b.call if resolved(a, b) else None
        totals[b.p, b.rule, outcome(b.n, answer)] += 1
        groups.setdefault(key, {})[b.p, b.rule] = answer
        if answer is not None:
            largest = max(largest, a.diff, b.diff)
        if not b.ppm and answer != b.n:
            failed.append(("pure", *b[:5]))
        if key == (5, 3, 0) and answer != (4 if (b.p, b.rule) == (0, "L") else 5):
            failed.append(("example", b.p, b.rule, answer))
    assert len(groups) == 312
    extra = weak = 0
    for (n, amp, j), answers in groups.items():
        early, late = answers[0, "E"], answers[0, "L"]
        if early is not None and late is not None:
            extra += int(early == n)-int(late == n)
        if n == 5 and abs(amp) == 100 and early == -1:
            weak += 1
        for rule in "LE":
            one, two = answers[1, rule], answers[2, rule]
            if one is not None and two is not None and one != two:
                failed.append(("pair", n, amp, j, rule, one, two))
            for p in (1, 2):
                raw, new = answers[0, rule], answers[p, rule]
                if raw is not None and new is not None:
                    moves[p, rule, outcome(n, raw), outcome(n, new)] += 1

    if largest >= .001:
        failed.append(("difference", largest))
    if not totals[0, "L", "wrong"] or not totals[0, "L", "no stop"]:
        failed.append(("raw L",))
    if extra <= 0 or not weak:
        failed.append(("raw E", extra, weak))
    for p in (1, 2):
        if sum(moves[p, "L", old, "correct"] for old in ("wrong", "no stop")) < 50:
            failed.append(("repairs", p))
        for rule in "LE":
            if totals[p, rule, "correct"] < 300:
                failed.append(("under 300", p, rule, totals[p, rule, "correct"]))
            if any(moves[p, rule, "correct", new] for new in ("wrong", "no stop")):
                failed.append(("regressions", p, rule))

    if details:
        print("p,rule,correct,wrong,no stop,open")
        for p in range(3):
            for rule in "LE":
                print(p, rule, *(totals[p, rule, x] for x in
                                 ("correct", "wrong", "no stop", "open")), sep=",")
        print("Resolved raw-to-projected transitions")
        for key in sorted(moves):
            print(*key, moves[key])
        print("More correct raw E than L", extra, "At five, raw E no stop at ±100", weak)
        print("Example", groups[5, 3, 0])
        print("Largest resolved p=1 vs p=2 brightness difference", largest)
        print("Largest space and time differences",
              max(x.space for x in driver+saved), max(x.time for x in driver+saved))
    print("496 compared 1872 decisions, open", sum(v for k, v in totals.items() if k[-1] == "open"))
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
                out.writerow([*row[:9], *("%.13g" % x for x in row[9:])])
    summarize(driver, read("controls.csv"), current, options.details)
