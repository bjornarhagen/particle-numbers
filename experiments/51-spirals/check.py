"""Reconstruct each annulus from complex coordinates and test the fixed rules."""
from collections import Counter
import csv
from math import isclose, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PHI = (1+sqrt(5))/2
GOLDEN = 1/PHI**2
CASES = {"golden": GOLDEN, "minus": GOLDEN-.0001, "plus": GOLDEN+.0001,
         "rational": 13/34, "silver": sqrt(2)-1}
RINGS = (64, 256, 1024, 4096, 16384)
GAPS = np.arange(1, 2049)


def load(name):
    with (HERE/name).open() as file:
        for row in csv.DictReader(file):
            yield {k: x if k == "kind" else float(x) if k in ("turns", "max_second_sq")
                   else int(x) for k, x in row.items()}


def offsets(kind, j, x):
    if kind == "rational":
        phases = (13*GAPS % 34)/34
    elif kind == "sweep":
        phases = ((2*j+1)*GAPS % 8192)/8192
    else:
        phases = (x*GAPS) % 1
    signed = np.where(phases > .5, phases-1, phases)
    side = np.sign(signed).astype(int)
    side[phases == .5] = 0
    return np.exp(2j*np.pi*signed), side


def direct(row, rotations):
    """Choose by distance between actual points, rotating each anchor to the real axis."""
    K, bound = row["K"], row["max_second_sq"]
    k = np.arange(K, 5*K//4)
    last = k[-1]
    assert len(k) == row["anchors"]
    assert 0 < bound < (sqrt(last+2049)-sqrt(last))**2
    # Independent, weaker lower bounds. Excluded gaps must lie farther away
    # than the observed second neighbor at every anchor in this annulus.
    lower = GAPS**2/(4*(last+GAPS))+K*abs(rotations-1)**2
    use = lower <= bound+1e-8
    gaps = GAPS[use]
    assert len(gaps) >= 2
    sites = np.sqrt(k[:, None]+gaps)*rotations[use]
    distance = abs(sites-np.sqrt(k)[:, None])**2
    i = np.arange(len(k))
    first = np.argmin(distance, axis=1)
    best = distance[i, first]
    distance[i, first] = np.inf
    second = np.argmin(distance, axis=1)
    runner = distance[i, second]
    distance[i, second] = np.inf
    assert isclose(runner.max(), bound, rel_tol=1e-8, abs_tol=1e-10)
    close = (runner-best <= 1e-10) | (distance.min(axis=1)-runner <= 1e-10)
    assert np.count_nonzero(close) == row["close_calls"]
    return np.minimum(gaps[first], gaps[second]), np.maximum(gaps[first], gaps[second])


def verify():
    fib = [1, 2]
    while fib[-1] < GAPS[-1]:
        fib.append(fib[-1]+fib[-2])
    adjacent = set(zip(fib, fib[1:]))
    data, expected = {}, {}
    for row in load("angles.csv"):
        key = row["kind"], row["index"], row["K"]
        assert key not in data
        data[key] = row
    cases = [(kind, -1, x) for kind, x in CASES.items()]
    cases.extend(("sweep", j, (j+.5)/4096) for j in range(2048))
    assert set(data) == {(kind, j, K) for kind, j, _ in cases for K in RINGS}
    golden = {}
    for kind, j, x in cases:
        rotations, side = offsets(kind, j, x)
        for K in RINGS:
            row = data[kind, j, K]
            assert abs(row["turns"]-x) < 1e-15
            left, right = direct(row, rotations)
            if kind == "golden":
                golden[K] = left, right
            a, b = golden[K]
            assert np.count_nonzero((a == left) & (b == right)) == row["same"]
            code, counts = np.unique(4096*left+right, return_counts=True)
            pairs = [(int(n//4096), int(n % 4096)) for n in code]
            modes = [p for p, count in zip(pairs, counts) if count == counts.max()]
            assert min(modes) == (row["gap1"], row["gap2"])
            assert len(modes) == row["tied_modes"] and counts.max() == row["modal_count"]
            strict = loose = 0
            for (a, b), n in zip(pairs, counts):
                sa, sb = side[a-1], side[b-1]
                exact = int(sa*sb < 0 and (a, b) in adjacent)
                near = int(sa*sb < 0 and .95*PHI <= b/a <= 1.05*PHI)
                strict += n*exact
                loose += n*near
                if kind != "sweep":
                    expected[kind, K, a, b] = n, sa, sb, exact, near
            assert (strict, loose) == (row["strict"], row["loose"])
    for row in load("neighbors.csv"):
        key = row["kind"], row["K"], row["gap1"], row["gap2"]
        assert expected.pop(key) == tuple(row[k] for k in ("count", "side1", "side2", "strict", "loose"))
    assert not expected
    return data


def check():
    data = verify()

    def hit(kind, j, K, field):
        row = data[kind, j, K]
        return 2*row[field] > row["anchors"]

    def score(kind, j, field):
        return sum(hit(kind, j, K, field) for K in RINGS)

    def sweep(field):
        distribution = Counter(score("sweep", j, field) for j in range(2048))
        return tuple(sum(v for k, v in distribution.items() if k >= level) for level in (1, 4, 5))

    strict, loose = sweep("strict"), sweep("loose")
    last = data["rational", -1, RINGS[-1]]
    predictions = [score("golden", -1, "strict") == 5,
                   (last["gap1"], last["gap2"]) == (34, 68),
                   score("silver", -1, "strict") <= 1,
                   loose[0] > .05*2048, strict[1] < .01*2048]
    for kind in ("minus", "plus"):
        predictions.append(hit(kind, -1, RINGS[0], "same") and not hit(kind, -1, RINGS[-1], "same"))
    # The sweep misses the opposite-turn interval around the golden input
    # for the pair (233,377). Check the two grid points on either side.
    x, y = [data["sweep", j, RINGS[-1]]["turns"] for j in (1564, 1565)]
    assert x < 144/377 < GOLDEN < 89/233 < y
    assert 89*377-144*233 == 1
    assert all(data["sweep", 1564, K]["same"] == K//4 for K in RINGS[:-1])
    assert data["sweep", 1564, RINGS[-1]]["same"] == 0
    print(f"51   Verified {len(data)} annuli. Sweep counts at 1+, 4+, 5 were "
          f"{strict} strict and {loose} loose. Met {sum(predictions)}/{len(predictions)} predictions.")


if __name__ == "__main__":
    check()
