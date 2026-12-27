"""Release two tapered copies around each candidate from experiment 50."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path

import numpy as np

import formation as base
from escape import Window, compile_sponge, shift
import winding

HERE = Path(__file__).resolve().parent
KEY = "h dt seed shear source outer"
PROBE = "x y z nx ny nz cx cy cz valid turn minimum mass peak core shell kept strength q0 half0"
SOURCES = ((0, 0, 62), (2, -1, 62), (1, 1, 72), (4, 1, 150))


def select():
    """Choose the first strongest eligible face on the old grid only."""
    peaks = {}
    with (HERE/"turns.csv").open() as file:
        for r in csv.DictReader(file):
            key = tuple(int(r[k]) for k in ("seed", "shear", "time"))
            if (key not in SOURCES or int(r["width"]) != 32 or float(r["h"]) != 1
                    or r["mode"] not in ("prepared", "noisy") or not int(r["kick"])
                    or int(r["after"]) or not r["q8"]):
                continue
            face = np.array([float(r[k]) for k in "x y z nx ny nz strength".split()])
            if key not in peaks or face[-1] > peaks[key][-1]:
                peaks[key] = face
    assert peaks.keys() == set(SOURCES)
    return peaks


def fixed(window, center, normal):
    offsets = winding.offsets(normal[None, :])
    sites = (offsets+center)/window.h+(window.n-1)/2
    valid, turn, low = winding.measure(window.f[2:], sites, 1)
    return int(valid[0]), int(turn[0]) if valid[0] else None, float(low[0])


def release(parent, center, outer):
    """Shift by whole cells, then taper around the true subcell position."""
    origin = np.rint(center/parent.h).astype(int)
    new_center = center-origin*parent.h
    x, y, z = np.ix_(*[(parent.coord-c)**2 for c in new_center])
    radius = np.sqrt(x+y+z)
    taper = .5+.5*np.cos(np.pi*np.clip((radius-8)/(outer-8), 0., 1.))
    assert max(abs(center))+outer < 32

    def cut(field):
        f = shift(field, origin, parent.n)
        f[0] = 1+(f[0]-1)*taper
        f[1:] *= taper
        return f

    setup = (parent.h, 32, parent.dt, 24, .8)
    return Window(parent.step, cut(parent.f), cut(parent.old), setup), new_center


def run(step, job):
    setup, source, face = job
    h, width, dt, inner = setup
    seed, shear, time = source
    mode = "noisy" if seed else "prepared"
    case = (*setup, mode, seed, shear, 1)
    parent, _, _ = base.launch(step, case)
    parent.advance(min(120, time))
    if time > 120:
        base.disturb(parent)
        parent.advance(time-120)

    center, normal = face[:3], face[3:6]
    initial = fixed(parent, center, normal)
    power = np.sum(parent.f[2:]**2, axis=0)
    stats = base.concentration(parent.coord, power, parent.charges(), center)
    if h == 1:
        assert initial[:2] == (1, 1) and abs(initial[2]-face[-1]) < 1e-9
    probes, records, hits = [], [], []
    for outer in (14, 18):
        key = (h, dt, seed, shear, time, outer)
        window, new_center = release(parent, center, outer)
        sample = fixed(window, new_center, normal)
        kept = int(sample[:2] == (1, 1) and sample[2] >= .1)
        assert sample[:2] == initial[:2] and abs(sample[2]-initial[2]) < 1e-10
        probes.append((*key, *center, *normal, *new_center, *initial, *stats[:4],
                       kept, sample[2], window.q0, window.half0))
        for elapsed in range(0, 121, 2):
            if elapsed:
                window.advance(2)
            history, turns = [], []
            tag = (*case, time+elapsed, 0)
            base.observe(window, tag, 0., history, turns)
            records.append((*key, elapsed, *history[0][len(tag):]))
            hits.extend((*key, elapsed, *row[len(tag):]) for row in turns)
        print(key, "retained initial turn", kept, "final faces", records[-1][-3], flush=True)
    return probes, records, hits


def main():
    step = compile_sponge(block_sums=True)
    peaks = select()
    jobs = [(grid, source, peaks[source]) for grid in (base.BASE, base.FINE) for source in SOURCES]
    cols = [PROBE, *(base.HEADERS[k].split(" after ")[1] for k in ("history", "turns"))]
    with (HERE/"probes.csv").open("w", newline="") as a, \
         (HERE/"records.csv").open("w", newline="") as b, \
         (HERE/"hits.csv").open("w", newline="") as c:
        files = (a, b, c)
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for i, (writer, fields) in enumerate(zip(writers, cols)):
            writer.writerow((KEY+(" time " if i else " ")+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for trial in pool.map(lambda job: run(step, job), jobs):
                for stream, writer, rows in zip(files, writers, trial):
                    writer.writerows(rows)
                    stream.flush()


if __name__ == "__main__":
    main()
