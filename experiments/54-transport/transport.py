"""Follow contour windings and test the surrounding 3D fields after isolation."""
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from itertools import product
import os
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SCALE = 10**7
TRACES = ((128, 1), (64, 1), (128, 2))
KEY = "id frame radius nodes stride"
HEADERS = {
    "balls": ("id h seed outer time center x y z q power dx dy dz cells unresolved "
              "inside outside square8 square12 positive8 negative8 positive12 negative12"),
    "paths": KEY+" time winding minimum angle_jump time_jump",
    "events": KEY+" tick j valid abc acd abd bcd ar ai br bi cr ci dr di",
}


@lru_cache(None)
def geometry(h):
    """Cubes touching the inner ball and complete squares in the ball or shell."""
    inner, outer = round(8/h), round(12/h)
    size = 2*outer+1
    grid = np.arange(size**3).reshape((size,)*3)
    d = np.arange(-outer, outer+1)**2
    near = np.minimum(d[:-1], d[1:])
    cells = sum(np.ix_(near, near, near)) <= inner**2
    corners = [grid[tuple(slice(i, i+size-1) for i in offset)][cells]
               for offset in product((0, 1), repeat=3)]
    squares = []
    # Grid-aligned ball center, so both distance extrema occur at corners.
    r2 = sum(np.ix_(d, d, d)).ravel()
    for i, j in ((0, 1), (1, 2), (2, 0)):
        a, b = np.eye(3, dtype=int)[[i, j]]
        indices = np.array([grid[tuple(slice(k, k+size-1) for k in offset)].ravel()
                            for offset in (0*a, a, a+b, b)])
        nearest = r2[indices].min(axis=0)
        farthest = r2[indices].max(axis=0)
        # Any omitted square on the outermost positive plane has at least
        # one corner beyond the outer radius.
        for mask in (farthest <= inner**2, (nearest > inner**2) & (farthest <= outer**2)):
            squares.append(indices[:, mask])
    return outer, np.array(corners), [np.concatenate(squares[j::2], axis=1) for j in (0, 1)]


def witnesses(a, b, sites):
    """Count squares winding in either direction, keeping the first as evidence."""
    # A winding square must straddle both axes in the complex plane.
    keep = np.ones(sites.shape[1], dtype=bool)
    for field in (a, b):
        f = field[sites]
        keep &= (f.min(axis=0) <= 0) & (f.max(axis=0) >= 0)
    sites = sites[:, keep]
    x, y = a[sites], b[sites]
    u, v = np.roll(x, -1, axis=0), np.roll(y, -1, axis=0)
    cross = x*v-u*y
    error = abs(x)+abs(y)+abs(u)+abs(v)+2
    pos, neg = (cross > error).all(axis=0), (cross < -error).all(axis=0)
    ok = np.flatnonzero(pos | neg)
    if not len(ok):
        return 0, "", 0, 0
    # Store the four flat indices in cyclic order, then all real and imaginary parts.
    k = ok[0]
    return (len(ok), " ".join(map(str, (*sites[:, k], *x[:, k], *y[:, k]))),
            np.count_nonzero(pos), np.count_nonzero(neg))


def ball(v, h, center):
    outer, corners, faces = geometry(h)
    region = tuple(slice(i-outer, i+outer+1) for i in center)
    field = v[(slice(None), *region)]
    assert field.shape[1:] == (2*outer+1,)*3 and abs(field).max() < 1
    a, b = np.rint(field.reshape(2, -1)*SCALE).astype(np.int64)
    x, y = a[corners], b[corners]
    u, w = x.sum(axis=0), y.sum(axis=0)
    # The ±1 uncertainty per component is the same convention as 53.
    missed = np.count_nonzero((x*u+y*w).min(axis=0) <= abs(u)+abs(w))
    inside, inner_example, p8, n8 = witnesses(a, b, faces[0])
    outside, shell_example, p12, n12 = witnesses(a, b, faces[1])
    assert not inside or missed
    return x.shape[1], missed, inside, outside, inner_example, shell_example, p8, n8, p12, n12


def link(a, b):
    """Signed cross product and an ambiguity flag for an edge through the origin."""
    p = a.conj()*b
    return p.imag, (p.real <= 0) & (abs(p.imag) <= 1e-12*abs(p))


def encloses(ab, bc, ca):
    pos = (ab > 0) & (bc > 0) & (ca > 0)
    neg = (ab < 0) & (bc < 0) & (ca < 0)
    return pos.astype(np.int8)-neg.astype(np.int8)


def side(z):
    """Oriented corners are old j, new j, new j+1, old j+1."""
    a, b = z[:-1], z[1:]
    c, d = np.roll(b, -1, axis=1), np.roll(a, -1, axis=1)
    ab, m1 = link(a, b)
    bc, m2 = link(b, c)
    cd, m3 = link(c, d)
    da, m4 = link(d, a)
    ac, m5 = link(a, c)
    bd, m6 = link(b, d)
    bad = m1 | m2 | m3 | m4 | m5 | m6
    signs = np.stack([encloses(ab, bc, -ac), encloses(ac, cd, da),
                      encloses(ab, bd, da), encloses(bc, cd, -bd)])
    signs[:, bad] = 0
    return bad, signs, (a, b, c, d)


def trace(key, z, ticks, paths, events):
    """Compare phase sums on circles to the signed triangle crossings."""
    *_, nodes, stride = key
    z = z[::stride, ::128//nodes]
    around = np.roll(z, -1, axis=1)
    phase = np.angle(around*z.conj())
    turns = np.rint(phase.sum(axis=1)/(2*np.pi)).astype(int)
    missing = link(z, around)[1].any(axis=1)
    bad, signs, corners = side(z)
    for flux in (signs[:2], signs[2:]):
        valid = ~bad.any(axis=1)
        assert np.array_equal(np.diff(turns)[valid], flux.sum(axis=(0, 2))[valid])
    temporal = np.angle(z[1:]*z[:-1].conj())
    for i, j in np.argwhere(bad | (signs != 0).any(axis=0)):
        values = [x for q in corners for x in (q[i, j].real, q[i, j].imag)]
        events.append((*key, i*stride, j, int(not bad[i, j]), *signs[:, i, j], *values))
    block = 2*ticks//stride
    for stop in range(0, len(z), block):
        start = max(0, stop-block+1)
        seq = " ".join("?" if missing[i] else str(turns[i]) for i in range(start, stop+1))
        paths.append((*key, stop*stride//ticks, seq, abs(z[start:stop+1]).min(),
                      abs(phase[start:stop+1]).max(), abs(temporal[max(0, start-1):stop]).max(initial=0)))


def scan(window, center, normal, key):
    from escape import centroid
    import winding

    h, coord = window.h, window.coord
    ticks = round(1/window.dt)
    points = winding.offsets(normal[None, :])
    eligible = np.flatnonzero(abs(coord) <= window.inner-12)
    original = np.argmin(abs(coord[None, :]-center[:, None]), axis=1)
    waves = np.empty((120*ticks+1, 2, 3, 128), complex)
    balls, paths, events = [], [], []
    for tick in range(len(waves)):
        if tick:
            window.advance(window.dt)
        v = window.f[2:]
        p = v[0]**2+v[1]**2
        loc = centroid(p, coord)
        if not tick:
            initial = loc
        delta = loc-initial
        centers = np.stack((center, center+delta))
        sites = (points[None, :, :]+centers[:, None, :])/h+(window.n-1)/2
        assert sites.min() >= 0 and sites.max() <= window.n-1
        x, y = winding.sample(v, sites.reshape(-1, 3))
        waves[tick] = (x+1j*y).reshape(2, 3, 128)
        if tick % (2*ticks) == 0:
            region = p[np.ix_(eligible, eligible, eligible)]
            peak = eligible[np.array(np.unravel_index(region.argmax(), region.shape))]
            q = window.charges().sum()
            assert abs(q+window.sinks[0]-window.q0) < 1e-9*window.q0
            for name, point in (("peak", peak), ("fixed", original)):
                balls.append((*key, tick//ticks, name, *coord[point], q, p[tuple(point)], *delta,
                              *ball(v, h, point)))
    for frame, name in enumerate(("fixed", "moving")):
        for j, radius in enumerate((4, 5, 6)):
            for nodes, stride in TRACES:
                trace((key[0], name, radius, nodes, stride), waves[:, frame, j], ticks, paths, events)
    print(key, len(events), "crossed or unresolved patches", flush=True)
    return balls, paths, events


def run(step, job):
    import formation
    import isolation

    number, setup, source, face = job
    seed, shear, time = source
    mode = "noisy" if seed else "prepared"
    parent, _, _ = formation.launch(step, (*setup, mode, seed, shear, 1))
    parent.advance(min(120, time))
    if time > 120:
        formation.disturb(parent)
        parent.advance(time-120)
    results = []
    for j, outer in enumerate((14, 18)):
        window, center = isolation.release(parent, face[:3], outer)
        key = (number*2+j, setup[0], seed, outer)
        results.append(scan(window, center, face[3:6], key))
    return results


def main():
    import formation
    import isolation
    from escape import compile_sponge

    step = compile_sponge(block_sums=True)
    faces = isolation.select()
    sources = [(grid, source, faces[source]) for grid in (formation.BASE, formation.FINE)
               for source in isolation.SOURCES]
    jobs = [(i, *args) for i, args in enumerate(sources)]
    with (HERE/"balls.csv").open("w", newline="") as a, \
         (HERE/"paths.csv").open("w", newline="") as b, \
         (HERE/"events.csv").open("w", newline="") as c:
        writers = [csv.writer(f, lineterminator="\n") for f in (a, b, c)]
        for writer, header in zip(writers, HEADERS.values(), strict=True):
            writer.writerow(header.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for results in pool.map(lambda job: run(step, job), jobs):
                for tables in results:
                    for writer, rows in zip(writers, tables, strict=True):
                        writer.writerows(rows)
                for f in (a, b, c):
                    f.flush()


if __name__ == "__main__":
    main()
