"""Search the real-field limit for windows of separation after a collision."""
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
import csv
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = (.125, .025, 160, 240, 8)
FINE = (.0625, .0125, 160, 240, 8)
KEY = "h dt width duration half_gap speed"
SUMMARY = "hits reached energy error hit1 hit2 hit3 hit4 hit5 t4 t5 t6 last middle"


def compile_solver():
    lib = HERE/"walls.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(HERE/"walls.cpp"), "-o", str(lib)], check=True)
    fun = C.CDLL(str(lib)).collide
    i, d, p = C.c_int, C.c_double, C.c_void_p
    fun.argtypes = [i, d, d, d, d, i, p, i, p]
    fun.restype = None
    return fun


def trial(solver, key, record=False):
    h, dt, width, duration, gap, speed = key
    n, steps = round(width/h), round(duration/dt)
    assert abs(n*h-width) < 1e-10 and abs(steps*dt-duration) < 1e-10
    assert all(abs(round(i/h)*h-i) < 1e-12 for i in (4, 5, 6))
    stride = round(.1/dt) if record else 0
    if record:
        assert abs(round(.25/h)*h-.25) < 1e-10
    trace = np.zeros((1+(steps//stride if stride else 0), 57))
    out = np.zeros(14)
    solver(n, h, dt, speed, gap, steps, out.ctypes.data, stride, trace.ctypes.data)
    assert np.isfinite(out).all()
    samples = [(*key, j*stride*dt, val[0]) for j, val in enumerate(trace)
               if stride and j*stride*dt <= out[12]+1e-10]
    if record:
        np.savez_compressed(HERE/f"collision-{speed:.7f}.npz", u=trace[:len(samples)])
    return (*key, *out), samples


def survey():
    # Speeds on nested grids. Count each shared endpoint once.
    return sorted({j/10000000 for start, end, step in
                   ((1800000, 2700000, 250), (1875000, 1935000, 25), (1878000, 1888000, 5))
                   for j in range(start, end+1, step)})


def batches():
    yield "main", BASE, survey()
    yield "fine", FINE, survey()
    speeds = [j/10000 for j in range(1800, 2701)]
    yield "coarse", (.125, .05, 160, 240, 8), speeds
    yield "time", (.125, .0125, 160, 240, 8), speeds
    yield "space", (.0625, .025, 160, 240, 8), speeds
    yield "wide", (.125, .025, 224, 240, 8), speeds[::10]
    yield "later", (.125, .025, 256, 420, 8), speeds


def windows(rows):
    def count(r):
        return int(r[6]) if r[7] == 3 else 0
    for hits, group in groupby(rows, key=count):
        part = list(group)
        if hits != 2:
            continue
        middle = part[len(part)//2]
        yield (*middle[:5], part[0][5], part[-1][5], len(part), middle[5],
               middle[11]-middle[10], 2/(middle[17]-middle[15]))


def write(writer, row):
    writer.writerow(f"{x:.13g}" for x in row)


def main():
    solver = compile_solver()
    with (HERE/"scan.csv").open("w", newline="") as file, \
         (HERE/"peaks.csv").open("w", newline="") as peaks, \
         (HERE/"events.csv").open("w", newline="") as events:
        writer, tab, trace = [csv.writer(f, lineterminator="\n") for f in (file, peaks, events)]
        writer.writerow((KEY+" "+SUMMARY).split())
        tab.writerow("h dt width duration half_gap first last samples middle interval outgoing".split())
        trace.writerow((KEY+" time field").split())
        chosen = (.1884, .1988, .213, .2264, .24, .265)
        selected = os.environ.get("WALL_BATCH", "all")
        if selected not in ("all", *(name for name, *_ in batches())):
            raise ValueError("Unknown WALL_BATCH")
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for name, grid, speeds in batches():
                if selected not in ("all", name):
                    continue
                rows = []
                def run(v):
                    return trial(solver, (*grid, v), record=grid == BASE and v in chosen)
                for i, (row, samples) in enumerate(pool.map(run, speeds)):
                    write(writer, row)
                    rows.append(row)
                    for sample in samples:
                        write(trace, sample)
                    if i % 1000 == 0:
                        print(name, i, row[:6], flush=True)
                        file.flush()
                for window in windows(rows):
                    write(tab, window)
                file.flush()
                peaks.flush()
                events.flush()


if __name__ == "__main__":
    main()
