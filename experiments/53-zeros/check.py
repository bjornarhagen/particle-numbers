"""Check complete ball coverage and the two integer certificates independently."""
import csv
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isclose, isfinite, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
RADII = (4, 6, 8)
SCALE = 10**7
CORNERS = tuple(product((0, 1), repeat=3))
SAMPLES = "id dx dy zmin values"
BOUNDS = "id h seed outer x y z peak q"+"".join(
    f" cells{r} unresolved{r} faces{r}" for r in RADII)


@lru_cache(None)
def geometry(radius):
    """All cubes touching a closed ball and all squares contained in it, in grid units."""
    ball = {(x, y, z) for x, y, z in product(range(-radius, radius+1), repeat=3)
            if x*x+y*y+z*z <= radius*radius}
    # The center is a grid vertex. The closest point of any cube is one
    # of its corners, so take every cube incident to a vertex of the ball.
    lower = {(x-i, y-j, z-k) for x, y, z in ball for i, j, k in CORNERS}
    vertices = {(x+i, y+j, z+k) for x, y, z in lower for i, j, k in CORNERS}
    index = {p: i for i, p in enumerate(sorted(vertices))}
    cells = [tuple(index[x+i, y+j, z+k] for i, j, k in CORNERS) for x, y, z in lower]
    # Only positive offsets from the least corner, once per orientation.
    squares = []
    for p in ball:
        x, y, z = p
        a, b, c = (x+1, y, z), (x, y+1, z), (x, y, z+1)
        for q, r, s in ((a, (x+1, y+1, z), b), (b, (x, y+1, z+1), c), (c, (x+1, y, z+1), a)):
            if q in ball and r in ball and s in ball:
                squares.append((index[p], index[q], index[r], index[s]))
    return index, cells, squares


def clearance(values):
    """A lower bound on |v| in integer units. None means exclusion failed."""
    u = sum(a for a, b in values)
    v = sum(b for a, b in values)
    # Minimize the projection over each independent ±1 component error.
    gap = min(u*a+v*b for a, b in values)-abs(u)-abs(v)
    if gap <= 0:
        return None
    # Divide by the direction's length and round down using only integers.
    # A strict exclusion can give zero here if the gap is sub-unit.
    return isqrt(gap*gap//(u*u+v*v))


def winding(values):
    """Sign of a certified turn, or zero if this test cannot prove a turn."""
    sign = 0
    a, b = values[-1]
    for c, d in values:
        cross = a*d-b*c
        if abs(cross) <= abs(a)+abs(b)+abs(c)+abs(d)+2:
            return 0
        if sign*cross < 0:
            return 0
        sign = 1 if cross > 0 else -1
        a, b = c, d
    return sign


def counts(samples, radius):
    index, cells, squares = geometry(radius)
    values = [samples[p] for p in index]
    bounds = [clearance([values[i] for i in cell]) for cell in cells]
    missed = bounds.count(None)
    witnessed = sum(bool(winding([values[i] for i in face])) for face in squares)
    assert missed or not witnessed
    return (len(cells), missed, witnessed), None if missed else min(bounds)


def controls():
    # Eight cubes through the origin, four more at each axial tangency.
    vertices, cells, squares = geometry(1)
    assert len(cells) == 32 and not squares and (2, 1, 1) in vertices
    assert clearance([(1, -1)]*8) is None and clearance([(2, -1)]*8) == 0
    assert winding([(2, 0), (0, 4), (-2, 0), (0, -4)]) == 0  # exactly on margin
    loop = [(5, 0), (0, 5), (-5, 0), (0, -5)]
    assert winding(loop) == 1 and winding(loop[::-1]) == -1
    # A straight zero line through x=y=1/2. The ball touches six
    # inconclusive cubes along it, with three complete winding squares.
    field = {p: (20*p[0]-10, 20*p[1]-10) for p in geometry(2)[0]}
    assert counts(field, 2)[0][1:] == (6, 3)
    counts_flat, floor = counts(dict.fromkeys(field, (0, 10)), 2)
    assert counts_flat[1:] == (0, 0) and floor == 9


def table(path, header):
    with path.open() as file:
        rows = csv.DictReader(file)
        assert rows.fieldnames == header.split()
        for row in rows:
            assert None not in row and all(row.values())
            yield row


def fields(folder):
    result = defaultdict(dict)
    columns = set()
    for row in table(folder/"samples.csv", SAMPLES):
        i, x, y, z = (int(row[k]) for k in ("id", "dx", "dy", "zmin"))
        assert (i, x, y) not in columns
        columns.add((i, x, y))
        values = iter(map(int, row["values"].split()))
        for j, pair in enumerate(zip(values, values, strict=True), z):
            assert max(map(abs, pair)) <= SCALE
            result[i][x, y, j] = pair
    assert result.keys() == set(range(16))
    return result


def endpoints():
    records = {}
    with (HERE.parent/"52-isolation"/"records.csv").open() as file:
        for row in csv.DictReader(file):
            if float(row["time"]) == 120:
                key = float(row["h"]), int(row["seed"]), int(row["outer"])
                assert key not in records
                records[key] = row
    assert records.keys() == set(product((1., 2/3), (0, 1, 2, 4), (14, 18)))
    return records


def check_peak(samples, peak):
    a, b = map(abs, samples[0, 0, 0])
    lo = max(a-1, 0)**2+max(b-1, 0)**2
    hi = (a+1)**2+(b+1)**2
    num, den = peak.as_integer_ratio()
    assert lo*den <= num*SCALE*SCALE <= hi*den


def check(folder=HERE):
    controls()
    records = endpoints()
    data = fields(folder)
    results = defaultdict(list)
    for row in table(folder/"bounds.csv", BOUNDS):
        i = int(row["id"])
        h, seed, outer = float(row["h"]), int(row["seed"]), int(row["outer"])
        ref = records.pop((h, seed, outer))
        for name in ("x", "y", "z", "peak", "q"):
            assert isfinite(float(row[name]))
            assert isclose(float(row[name]), float(ref[name]), rel_tol=1e-10, abs_tol=1e-12)
        samples = data.pop(i)
        grid_radii = {r: r if h == 1 else 3*r//2 for r in RADII}
        assert samples.keys() == geometry(grid_radii[8])[0].keys()
        check_peak(samples, float(ref["peak"]))
        for r, size in grid_radii.items():
            measured, floor = counts(samples, size)
            expected = tuple(int(row[f"{k}{r}"]) for k in ("cells", "unresolved", "faces"))
            assert measured == expected, (i, r, expected)
            results[r, seed == 0].append((floor, measured[2]))
    assert not records and not data
    print("53   Verified 16 endpoint fields. Results by radius")
    for r in RADII:
        floors = [v for v, _ in results[r, False] if v is not None]
        lower = f", |v| >= {min(floors)/SCALE:.7f}" if len(floors) == 12 else ""
        prepared = sum(v is not None for v, _ in results[r, True])
        winding_count = sum(f > 0 for _, f in results[r, True])
        print(f"     {r}   Spontaneous {len(floors)}/12 zero-free{lower}. "
              f"Prepared {prepared}/4 zero-free, {winding_count}/4 with winding.")


if __name__ == "__main__":
    check()
