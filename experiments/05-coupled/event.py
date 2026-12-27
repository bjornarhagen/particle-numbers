"""Revisit a selected twist at every solver step. Run after paired.py."""
import csv
import json

import numpy as np

from paired import FIRST, HERE, L, circles, components, sample, snapshots, winding
from tracking import slab

SEED = FIRST + 5
LOW = np.array([3., 21., 1.5])
SIDE = 8.


def paths(crop, mirror=False):
    # The 02 tracer reports coordinates on a cube of side L, including for crops.
    curves = components(crop, mirror)
    assert all(c["closed"] for c in curves)
    return [c["path"]*(SIDE/L)+LOW for c in sorted(curves, key=lambda c: -c["length"])]


def inspect(n, g, writer):
    dt = .4*L/n
    times = np.arange(round(6.8/dt), round(8.2/dt)+1)*dt
    region = tuple(slice(round(x*n/L), round((x+SIDE)*n/L)) for x in LOW)
    frames = []
    prev = None
    for time, u, v in snapshots(SEED, n, g, times):
        crop = u[(slice(None),)+region].copy()
        curves = paths(crop)
        sheets = chi = ""
        if prev is not None:
            a, b, sheets, chi = slab(np.stack((prev, crop)))
            assert (a, b) == (len(frames[-1]["loops"]), len(curves))
        prev = crop
        t = round(float(time), 2)
        loops = []
        probes = circles(u, curves)
        for path, passed in zip(curves, probes):
            length, points, z = sample(path, v)
            turns = winding(z)
            loops.append(dict(length=round(float(length), 6), around_unit=bool(passed),
                              along=None if turns is None else abs(turns),
                              min_v=round(float(abs(z).min()), 7),
                              samples=np.c_[points, z.real, z.imag].round(6).tolist()))
        frames.append(dict(time=t, loops=loops))
        # Independently reconstruct the longest contour with reflected tetrahedra.
        row = [SEED, n, g, t, len(loops), sheets, chi]
        if loops:
            mirror = paths(crop, True)
            other = winding(sample(mirror[0], v)[2]) if mirror else None
            first = loops[0]
            row += [first["length"], int(first["around_unit"]), first["min_v"],
                    first["along"], None if other is None else abs(other)]
        else:
            row += [""]*5
        writer.writerow(row)
    return dict(seed=SEED, sites_per_axis=n, g=g, frames=frames)


if __name__ == "__main__":
    with (HERE/"event.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("seed sites_per_axis g time closed_loops sheets_since_prev chi_since_prev "
                        "longest_length around_unit min_v abs_along mirrored_abs_along".split())
        runs = [inspect(n, g, writer) for n in (64, 128) for g in (0, 4)]
    (HERE/"event.json").write_text(json.dumps(runs, separators=(",", ":"))+"\n")
