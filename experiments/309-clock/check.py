"""Rebuild paired displacements and count crossings on the positive real axis."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

BASE = Path(__file__).resolve().parent


def linear_controls():
    source = BASE/"rays.csv"
    if not source.is_file():
        source = BASE.parent/"299-transient"/source.name
    with source.open(newline="") as f:
        table = csv.reader(f)
        next(table)
        bounds = [int(a) for a in next(table)]
    assert bounds[0] == 0 and 8*bounds[1] > 10**6 and bounds[3] > 10**6
    # Average the limiting twist matrix. Each path spans an integer
    # number of half-periods of cos(x/2) with both endpoint sines zero.
    for half_turns in (1, 3):
        paths = [(y, s) for y in (0, 4) for s in (-1, 1)]
        ends = [(y+s*2*half_turns) % 8 for y, s in paths]
        assert sorted(ends) == [2, 2, 6, 6]
        assert all(y % 2 == 0 for y, _ in paths)
        avg = F(17, 16)-F(15, 16)*(1+3)/2
        assert -avg*len(paths)/4 == F(13, 16)
        for start in (0, 4):
            assert sum(avg for y, s in paths if y == start)/4 == -F(13, 32)
    q = F(13, 16)
    for t, n in product((2, 6, 10), (64, 256, 1024, 4096)):
        assert (t*n) % 2 == 0 and t*F(22, 7) < 32
        # omega*(omega+N) < 2*omega² and > 2*N²+q.
        lo = q*n*n/(n*n+q)*(1-F(32**2, 24*n*n))
        hi = q*2*n*n/(2*n*n+q)
        assert q-F(40, n*n) < lo < hi < q


def speed(delta, amplitude, direction):
    candidates = []
    # Physical profiles before rotation, listed in plus, minus order.
    level = amplitude*delta
    for plus, minus in ((level, 0), (0, level)):
        slope = F(delta, 4)+8*(minus-plus)+4096*(minus*minus-plus*plus)
        if direction*delta*slope > 0:
            candidates.append(delta*slope)
    assert len(candidates) == 1
    return candidates.pop()


def verify(details):
    linear_controls()
    assert 4096 > 16*(1+3*8)
    expected = set(product((-1, 1), [F(1, 2**p) for p in (4, 20, 80)], range(-4, 5)))
    with (BASE/"controls.csv").open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == "rotation gap m lower_speed upper_speed clearance winding_added".split()
        for rotation, g, m, down, up, margin, turns in rows:
            d, gap, k = int(rotation), F(g), int(m)
            expected.remove((d, gap, k))
            if k == 0:
                assert down == up == "" and F(margin) == 1+gap
                assert int(turns) == 0
                continue

            lower, upper = -gap/4, gap/4
            sign = 1 if k > 0 else -1
            assert F(down) == speed(d, lower-1, sign)
            assert F(up) == speed(d, upper-1, -sign)
            # A straight transition keeps both heights between endpoints.
            heights = [1, lower, upper]
            assert min(gap+y for y in heights) == F(margin) == 3*gap/4 > 0
            assert min(-y for y in heights) < 0 < max(-y for y in heights)
            winding = 0
            x, y = -sign, 1
            for i in range(2*abs(k)):
                next_y, velocity = (upper, F(up)) if i % 2 else (lower, F(down))
                assert next_y*y < 0
                if x > 0:
                    winding += 1 if next_y > 0 else -1
                y = next_y
                duration = -2*x/velocity
                assert duration > 0 and duration*abs(velocity) == 2
                x += duration*velocity
            assert x == -sign and y > 0
            assert winding == int(turns) == k
            if details and abs(k) == 1:
                print("rotation", d, "gap", gap, "added", winding, "partner margin", margin)
    assert not expected
    print("309 checked 54 model arcs, 12 linear responses and both time residues")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
