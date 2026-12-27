"""Verify shell witnesses, contour windings and both triangulations of each crossing."""
from collections import defaultdict
import csv
from itertools import product
from math import dist, hypot, isclose, isfinite, pi
from pathlib import Path
import sys

import numpy as np

import transport


HERE = Path(__file__).resolve().parent
GRIDS = (1., 2/3)
SEEDS = (0, 2, 1, 4)
CASES = tuple(product(GRIDS, SEEDS, (14, 18)))
TRACES = ((128, 1), (64, 1), (128, 2))
TIMES = range(0, 121, 2)


def controls():
    """Translate a zero through a unit circle in each direction and at rest."""
    turn = np.exp((2j*pi/128)*np.arange(128))
    x = np.linspace(.15, 2, 9)
    for sign in (1, -1):
        for shift, change in ((x, -sign), (x[::-1], sign), (x*0, 0)):
            z = turn[None, :]**sign-(1+.031j)*shift[:, None]
            for nodes, stride in TRACES:
                paths, events = [], []
                transport.trace((0, "fixed", 5, nodes, stride), z, 4, paths, events)
                assert len(events) == abs(change)
                if change:
                    event, = events
                    assert event[7] and sum(event[8:10]) == sum(event[10:12]) == change
    # A vertex exactly at zero makes adjacent patches unresolved.
    z = turn[None, :]-np.linspace(0, 2, 9)[:, None]
    paths, events = [], []
    transport.trace((0, "fixed", 5, 128, 1), z, 4, paths, events)
    assert "?" in paths[1][6] and any(not row[7] for row in events)
    for h in GRIDS:
        grid = np.indices((40,)*3)-20
        v = .01*(grid[:2]-.25)
        center = np.full(3, 20)
        n, missed, inner, outer, *_ = transport.ball(v, h, center)
        assert missed and inner and outer
        v[0] += .5
        assert transport.ball(v, h, center)[:4] == (n, 0, 0, 0)


def read(path):
    with path.open() as file:
        rows = csv.DictReader(file)
        if path.stem in transport.HEADERS:
            assert rows.fieldnames == transport.HEADERS[path.stem].split()
        for row in rows:
            assert None not in row and None not in row.values()
            yield row


def run_id(r):
    return CASES.index((float(r["h"]), int(r["seed"]), int(r["outer"])))


def square(text, h, inside, positive, negative):
    """Check orientation, clearance, geometry and all four robust cross products."""
    assert min(positive, negative) >= 0 and bool(text) == (positive+negative > 0)
    if not text:
        return
    values = list(map(int, text.split()))
    assert len(values) == 12
    edge = round(12/h)
    size = 2*edge+1
    pts = []
    for index in values[:4]:
        assert 0 <= index < size**3
        p = tuple(index//(size**i) % size-edge for i in (2, 1, 0))
        radius2 = sum(c*c for c in p)
        assert radius2 <= edge**2 and (radius2 <= round(8/h)**2) == inside
        pts.append(p)
    assert len(set(pts)) == 4 and all(dist(pts[i-1], p) == 1 for i, p in enumerate(pts))
    pairs = list(zip(values[4:8], values[8:]))
    signs = set()
    for (a, b), (c, d) in zip(pairs, pairs[1:]+pairs[:1]):
        cross = a*d-b*c
        assert abs(cross) > abs(a)+abs(b)+abs(c)+abs(d)+2
        signs.add(cross > 0)
    sign, = signs
    assert (positive if sign else negative) > 0


def balls(folder, previous):
    final = {int(r["id"]): r for r in read(HERE.parent/"53-zeros"/"bounds.csv")}
    probes = {run_id(r): r for r in read(HERE.parent/"52-isolation"/"probes.csv")}
    data, unequal = {}, set()
    for r in read(folder/"balls.csv"):
        i, t, center = int(r["id"]), int(r["time"]), r["center"]
        assert i == run_id(r) and (i, t, center) not in data
        sample = previous[i, t]
        h = CASES[i][0]
        for name in ("cells", "unresolved", "inside", "outside",
                     "positive8", "negative8", "positive12", "negative12"):
            r[name] = int(r[name])
        assert r["cells"] == (2752 if h == 1 else 8552)
        assert 0 <= r["unresolved"] <= r["cells"]
        assert r["unresolved"] or not r["inside"]
        for radius, what in ((8, "inside"), (12, "outside")):
            a, b = r[f"positive{radius}"], r[f"negative{radius}"]
            assert a+b == r[what]
            square(r[f"square{radius}"], h, radius == 8, a, b)
        assert isclose(float(r["q"]), float(sample["q"]), rel_tol=1e-10)
        if center == "peak":
            # The site is brightest within |x_i| <= 12. 52 stores the brightest
            # power in a radius-8 neighborhood, which can reach beyond that cut.
            if not isclose(float(r["power"]), float(sample["peak"]), rel_tol=1e-10):
                assert 0 <= float(r["power"]) < float(sample["peak"])
                assert max(abs(float(r[k])) for k in "xyz") > 4
                assert tuple(float(r[k]) for k in "xyz") == (-11.5, 10.5, 1.5)
                assert isclose(float(r["power"]), .19273886144167707, rel_tol=1e-10)
                assert isclose(float(sample["peak"]), .20268691691552648, rel_tol=1e-10)
                unequal.add((i, t))
            assert all(abs(float(r[k])-float(sample[k])) < 1e-10 for k in "xyz")
            if t == 120:
                assert r["inside"] == int(final[i]["faces8"])
                assert r["unresolved"] == int(final[i]["unresolved8"])
        else:
            assert all(abs(float(r[k])-float(probes[i]["c"+k])) <= h/2+1e-10 for k in "xyz")
        data[i, t, center] = r
    assert data.keys() == set(product(range(16), TIMES, ("fixed", "peak")))
    assert unequal == {(6, 72)}
    for i, t in product(range(16), TIMES):
        for k in "xyz":
            assert data[i, t, "fixed"][k] == data[i, 0, "fixed"][k]
            assert data[i, t, "fixed"]["d"+k] == data[i, t, "peak"]["d"+k]
    return data


def patch(r):
    """Solve for zero in barycentric coordinates using a different triangle test."""
    a, b, c, d = [(float(r[k+"r"]), float(r[k+"i"])) for k in "abcd"]

    def area(u, v):
        return u[0]*v[1]-v[0]*u[1]

    def triangle(p, q, s):
        u, v = (q[0]-p[0], q[1]-p[1]), (s[0]-p[0], s[1]-p[1])
        det = area(u, v)
        if not det:
            return 0
        x, y = -area(p, v)/det, area(p, u)/det
        return (1 if det > 0 else -1) if x > 0 and y > 0 and x+y < 1 else 0

    valid = all(abs(area(p, q)) > 1e-12*hypot(*p)*hypot(*q) or p[0]*q[0]+p[1]*q[1] > 0
                for p, q in ((a, b), (b, c), (c, d), (d, a), (a, c), (b, d)))
    assert valid == int(r["valid"])
    signs = tuple(int(r[k]) for k in ("abc", "acd", "abd", "bcd"))
    if valid:
        assert signs == (triangle(a, b, c), triangle(a, c, d), triangle(a, b, d), triangle(b, c, d))
        assert any(signs) and sum(signs[:2]) == sum(signs[2:])
    else:
        assert not any(signs)
    return valid, signs


def path_key(r):
    return int(r["id"]), r["frame"], int(r["radius"]), int(r["nodes"]), int(r["stride"])


def paths(folder):
    events, turns = defaultdict(dict), defaultdict(list)
    for r in read(folder/"events.csv"):
        k = path_key(r)
        t, j = int(r["tick"]), int(r["j"])
        assert (t, j) not in events[k] and 0 <= j < k[3]
        assert 0 <= t < round(480/CASES[k[0]][0]) and not t % k[4]
        events[k][t, j] = patch(r)
    samples = {}
    for r in read(folder/"paths.csv"):
        k = path_key(r)
        t = int(r["time"])
        assert t in TIMES and (k, t) not in samples
        assert isfinite(float(r["minimum"])) and float(r["minimum"]) >= 0
        assert all(0 <= float(r[n]) <= pi for n in ("angle_jump", "time_jump"))
        seq = [None if s == "?" else int(s) for s in r["winding"].split()]
        count = round(8/CASES[k[0]][0]/k[4])
        assert len(seq) == (count if t else 1)
        assert len(turns[k]) == (1+(t//2-1)*count if t else 0)
        turns[k].extend(seq)
        samples[k, t] = r
    expected = {(i, f, r, n, s) for i in range(16) for f in ("fixed", "moving")
                for r in (4, 5, 6) for n, s in TRACES}
    assert turns.keys() == expected and events.keys() <= expected
    for k, seq in turns.items():
        i, frame, radius, nodes, stride = k
        assert len(seq) == 1+round(480/CASES[i][0]/stride) and seq[0] == 1
        assert seq == turns[i, frame, radius, nodes, 1][::stride]
        delta, unresolved = defaultdict(int), set()
        for (tick, j), (valid, signs) in events[k].items():
            if valid:
                delta[tick//stride] += sum(signs[:2])
            else:
                unresolved.add(tick//stride)
        for idx, (u, v) in enumerate(zip(seq, seq[1:])):
            if idx not in unresolved:
                assert u is not None and v is not None and v-u == delta.get(idx, 0)
    for p in read(HERE.parent/"52-isolation"/"probes.csv"):
        i = run_id(p)
        low = min(float(samples[(i, "fixed", r, 128, 1), 0]["minimum"]) for r in (4, 5, 6))
        assert abs(low-float(p["strength"])) < 1e-10
    return events, turns


def crossings(events, i, radius, nodes=128, stride=1, frame="fixed", diagonal=0):
    """All signed crossings and their time and angular bins in physical units."""
    h = CASES[i][0]
    result = []
    for (tick, j), (valid, signs) in sorted(events[i, frame, radius, nodes, stride].items()):
        if not valid:
            result.append((tick*h/4, (tick+stride)*h/4, (j+.5)*360/nodes, None))
        else:
            for sign in signs[diagonal:diagonal+2]:
                if sign:
                    result.append((tick*h/4, (tick+stride)*h/4, (j+.5)*360/nodes, sign))
    return result


def near(a, b):
    return abs((a[2]-b[2]+180) % 360-180) <= 60


def simple(events, i, nodes, stride, diagonal):
    triplets = [crossings(events, i, r, nodes, stride, diagonal=diagonal) for r in (4, 5, 6)]
    if any(len(seq) != 1 or seq[0][-1] != -1 for seq in triplets):
        return False
    a, b, c = (seq[0] for seq in triplets)
    return a[1] <= b[0] and b[1] <= c[0] and near(a, b) and near(b, c) and near(a, c)


def agree(events, i, j):
    """For two successful runs, even the extreme ends of the bins must agree."""
    for r, (n, s), d in product((4, 5, 6), TRACES, (0, 2)):
        a, = crossings(events, i, r, n, s, diagonal=d)
        b, = crossings(events, j, r, n, s, diagonal=d)
        if not near(a, b) or max(a[1]-b[0], b[1]-a[0]) > 2:
            return False
    return True


def timeline(data, i, center):
    """First clear sample, end of first clear interval, last witness and final clear onset."""
    records = {t: data[i, t, center] for t in TIMES}
    witness = [t for t, r in records.items() if r["inside"]]
    clear = [t for t, r in records.items() if not r["unresolved"]]
    shell = [t for t in clear if records[t]["outside"]]
    first = clear[0] if clear else None
    end = next((t-2 for t in TIMES if t > first and t not in clear), 120) if clear else None
    onset = max((t for t in TIMES if t not in clear), default=-2)+2
    return first, end, max(witness, default=None), onset if onset <= 120 else None, len(shell)


def check(folder=HERE, details=False):
    controls()
    previous = {(run_id(r), int(r["time"])): r for r in read(HERE.parent/"52-isolation"/"records.csv")}
    data = balls(folder, previous)
    events, turns = paths(folder)
    clean, robust, translated = [], [], []
    cases = defaultdict(list)
    for i, (h, seed, outer) in enumerate(CASES):
        if seed == 0:
            assert all(set(turns[k]) == {1} and not events[k] for k in turns if k[0] == i)
            continue
        if simple(events, i, 128, 1, 0):
            clean.append(i)
        if all(simple(events, i, n, s, d) for n, s in TRACES for d in (0, 2)):
            robust.append(i)
        if set(turns[i, "moving", 5, 128, 1]) == {1}:
            translated.append(i)
        miss = next(t for t in TIMES if int(previous[i, t]["large"]) == 0)
        record = data[i, miss, "peak"]
        state = "witness" if record["inside"] else "ambiguous" if record["unresolved"] else "clear"
        cases[state].append(i)
        if details:
            print(i, "first detector miss", miss, state)
            for frame in ("peak", "fixed"):
                print("  ", frame, timeline(data, i, frame))
            for radius in (4, 5, 6):
                seq = crossings(events, i, radius)
                counts = [len(crossings(events, i, radius, n, s, diagonal=d))
                          for n, s in TRACES for d in (0, 2)]
                print("  ", radius, counts, "first", seq[0] if seq else None)
    print(f"54   Verified {len(data)} ball tests, {len(turns)} contour histories and four controls.")
    pairs = [(seed, outer) for i, (h, seed, outer) in enumerate(CASES)
             if h == 1 and i in robust and i+8 in robust and agree(events, i, i+8)]
    replicated = [seed for seed in SEEDS if all((seed, cut) in pairs for cut in (14, 18))]
    print("     Matching grids (seed, cut)", pairs, "both cuts", replicated)
    print("     Single passages among twelve copies, main readings", clean, "all samplings", robust)
    print("     Moving circles holding +1", translated, "at first detector miss", dict(cases))


if __name__ == "__main__":
    check(details="--details" in sys.argv)
