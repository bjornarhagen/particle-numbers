"""Certify exclusion of zero, or witness winding, directly on the 52 endpoints."""
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import product
import os
from pathlib import Path

import numpy as np

import formation
import isolation
from escape import compile_sponge

HERE = Path(__file__).resolve().parent
RADII = (4, 6, 8)
SCALE = 10**7


def geometry(window, index):
    radius = round(max(RADII)/window.h)
    d = np.arange(-radius-1, radius+2)
    crop = np.ix_(*(d+i for i in index))
    values = np.moveaxis(window.f[2:][(slice(None), *crop)], 0, -1)
    assert np.max(abs(values)) < 1
    rounded = np.rint(values*SCALE).astype(np.int64)
    assert np.max(abs(rounded-SCALE*values)) <= .51
    # The nearest point in each cell to this grid-centered peak is a vertex.
    near = np.minimum(d[:-1]**2, d[1:]**2)
    x, y, z = np.ix_(near, near, near)
    minimum = x+y+z
    sites = np.zeros(rounded.shape[:-1], dtype=bool)
    vertices = {}
    for offset in product((0, 1), repeat=3):
        loc = tuple(slice(k, k+len(d)-1) for k in offset)
        vertices[offset] = rounded[loc]
        sites[loc] |= minimum <= radius**2

    # The sum gives a fixed direction from integer data. Maximum dot
    # product magnitude is below 16 * 10^14, safe in signed int64.
    direction = sum(vertices.values())
    tolerance = np.abs(direction).sum(axis=-1)
    good = np.logical_and.reduce([(p*direction).sum(axis=-1) > tolerance
                                  for p in vertices.values()])

    # Each face is represented once by its lower corner. The positive-most
    # plane is strictly outside the ball, so its faces are never needed.
    squared = sum(v*v for v in np.ix_(d, d, d))
    faces = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        a, b = np.eye(3, dtype=int)[[i, j]]
        keys = [tuple(k) for k in (a*0, a, a+b, b)]
        corners = [vertices[key] for key in keys]
        far = np.maximum.reduce([squared[tuple(slice(k, k+len(d)-1) for k in key)]
                                 for key in keys])
        positive, negative = [], []
        for p, q in zip(corners, corners[1:]+corners[:1]):
            cross = p[..., 0]*q[..., 1]-p[..., 1]*q[..., 0]
            error = abs(p).sum(axis=-1)+abs(q).sum(axis=-1)+2
            positive.append(cross > error)
            negative.append(cross < -error)
        turns = np.logical_and.reduce(positive) | np.logical_and.reduce(negative)
        faces.append(far[turns])

    scores = []
    for r in RADII:
        r2 = round(r/window.h)**2
        cells = minimum <= r2
        unresolved = np.count_nonzero(cells & ~good)
        witnesses = sum(np.count_nonzero(a <= r2) for a in faces)
        assert not witnesses or unresolved
        scores.extend((np.count_nonzero(cells), unresolved, witnesses))

    rows = []
    for i, j in np.argwhere(sites.any(axis=2)):
        k = np.flatnonzero(sites[i, j])
        assert k[-1]-k[0]+1 == len(k)
        values = " ".join(map(str, rounded[i, j, k].ravel().tolist()))
        rows.append((d[i], d[j], d[k[0]], values))
    return scores, rows


def run(step, job):
    setup, source, face = job
    h, _, _, _ = setup
    seed, shear, time = source
    mode = "noisy" if seed else "prepared"
    parent, _, _ = formation.launch(step, (*setup, mode, seed, shear, 1))
    parent.advance(min(120, time))
    if time > 120:
        formation.disturb(parent)
        parent.advance(time-120)
    results = []
    for outer in (14, 18):
        window, _ = isolation.release(parent, face[:3], outer)
        window.advance(120)
        power = window.f[2]**2+window.f[3]**2
        eligible = np.flatnonzero(abs(window.coord) <= window.inner-12)
        region = power[np.ix_(eligible, eligible, eligible)]
        index = eligible[np.array(np.unravel_index(region.argmax(), region.shape))]
        scores, rows = geometry(window, index)
        q = window.charges().sum()
        assert abs(q+window.sinks[0]-window.q0) < window.q0*1e-9
        info = (h, seed, outer, *window.coord[index], power[tuple(index)], q, *scores)
        results.append((info, rows))
        print(h, seed, outer, scores, flush=True)
    return results


def main():
    step = compile_sponge(block_sums=True)
    peaks = isolation.select()
    jobs = [(grid, source, peaks[source]) for grid in (formation.BASE, formation.FINE)
            for source in isolation.SOURCES]
    with (HERE/"bounds.csv").open("w", newline="") as out, \
         (HERE/"samples.csv").open("w", newline="") as data:
        table = csv.writer(out, lineterminator="\n")
        samples = csv.writer(data, lineterminator="\n")
        table.writerow("id h seed outer x y z peak q".split()+
                       [f"{k}{r}" for r in RADII for k in ("cells", "unresolved", "faces")])
        samples.writerow("id dx dy zmin values".split())
        index = 0
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for results in pool.map(lambda job: run(step, job), jobs):
                for info, rows in results:
                    table.writerow((index, *info))
                    samples.writerows((index, *r) for r in rows)
                    index += 1
                out.flush()
                data.flush()


if __name__ == "__main__":
    main()
