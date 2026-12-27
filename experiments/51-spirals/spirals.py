"""Nearest later neighbors on a constant-angle spiral. Run python run.py 51."""
import csv
from math import sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PHI = (1+sqrt(5))/2
GOLDEN = (3-sqrt(5))/2
NAMED = (("golden", GOLDEN), ("minus", GOLDEN-.0001), ("plus", GOLDEN+.0001),
         ("rational", 13/34), ("silver", sqrt(2)-1))
ANNULI = (64, 256, 1024, 4096, 16384)
GAPS = np.arange(1, 2049)
BASE = len(GAPS)+1
ANGLE = ("kind index turns K anchors gap1 gap2 modal_count tied_modes close_calls "
         "strict loose same max_second_sq")
NEIGHBOR = "kind K gap1 gap2 count side1 side2 strict loose"


def inputs():
    for kind, x in NAMED:
        yield kind, -1, x
    for j in range(2048):
        yield "sweep", j, (j+.5)/4096


def offsets(kind, x):
    """Exact integer residues for the rational input. Half turns have no side."""
    if kind == "rational":
        y = ((13*GAPS+17) % 34-17)/34
    else:
        y = GAPS*x
        y -= np.rint(y)
    side = np.sign(y).astype(int)
    side[abs(y) == .5] = 0
    return 4*np.sin(np.pi*y)**2, side


def distance_parts(k, q):
    r, s = np.sqrt(k), np.sqrt(k+q)
    return (q/(r+s))**2, r*s


def annulus(K):
    """Bound squared distance over the entire annulus before testing each k."""
    anchors = np.arange(K, 5*K//4)
    radial_hi, angular_lo = distance_parts(anchors[0], GAPS)
    radial_lo, angular_hi = distance_parts(anchors[-1], GAPS)
    beyond, _ = distance_parts(anchors[-1], BASE)

    def nearest(factors):
        # Two gaps have upper bounds <= cutoff. Any gap with lower bound
        # above it cannot win. Include a cushion for near-ties and roundoff.
        lower = radial_lo+angular_lo*factors
        upper = radial_hi+angular_hi*factors
        cutoff = np.partition(upper, 1)[1]
        assert cutoff+1e-9 < beyond
        use = lower <= cutoff+1e-9
        q = GAPS[use]
        radial, angular = distance_parts(anchors[:, None], q)
        cost = radial+angular*factors[use]
        order = np.argsort(cost, axis=1, kind="stable")[:, :3]
        scores = np.take_along_axis(cost, order, axis=1)
        close = (np.min(np.diff(scores, axis=1), axis=1) <= 1e-10).sum()
        a, b = np.sort(q[order[:, :2]], axis=1).T
        return a*BASE+b, close, scores[:, 1].max()

    return nearest


def main():
    next_fib = np.zeros(BASE, dtype=int)
    a, b = 1, 2
    while a < BASE:
        next_fib[a] = b
        a, b = b, a+b
    find = {K: annulus(K) for K in ANNULI}
    golden = {}
    with (HERE/"angles.csv").open("w", newline="") as out, \
         (HERE/"neighbors.csv").open("w", newline="") as counts:
        angles, neighbors = (csv.writer(f, lineterminator="\n") for f in (out, counts))
        angles.writerow(ANGLE.split())
        neighbors.writerow(NEIGHBOR.split())
        for kind, index, x in inputs():
            factors, side = offsets(kind, x)
            for K in ANNULI:
                pairs, close, limit = find[K](factors)
                if kind == "golden":
                    golden[K] = pairs
                same = np.count_nonzero(pairs == golden[K])
                unique, freq = np.unique(pairs, return_counts=True)
                a, b = np.divmod(unique, BASE)
                left, right = side[a-1], side[b-1]
                opposite = left*right == -1
                strict = (opposite & (next_fib[a] == b)).astype(int)
                loose = (opposite & (abs(b/a/PHI-1) <= .05)).astype(int)
                m = np.argmax(freq)
                ties = np.count_nonzero(freq == freq[m])
                angles.writerow((kind, index, x, K, len(pairs), a[m], b[m], freq[m], ties,
                                 close, freq@strict, freq@loose, same, limit))
                if kind != "sweep":
                    for row in zip(a, b, freq, left, right, strict, loose):
                        neighbors.writerow((kind, K, *row))


if __name__ == "__main__":
    main()
