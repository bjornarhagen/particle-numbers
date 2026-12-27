"""Continue the audited alternating solution, test its winding and isolate the crossing."""
import csv
import hashlib
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
for library, sibling in (("singlezero.py", "399-singlezero"), ("series.py", "395-oneleft")):
    path = HERE if (HERE/library).is_file() else HERE.parent/sibling
    sys.path.insert(0, str(path))

import oneleft
import series
import singlezero


DIGEST = "4ac5d03a3d0da300db7d4317adc057eac2937885b8c4f72601e20a97cfa51a2d"
G, M = 2**96, 192
S = 5*G


def launch():
    source = HERE/"handoff.csv"
    if not source.exists():
        source = HERE.parent/"402-branch"/"handoff.csv"
    payload = source.read_bytes()
    assert hashlib.sha256(payload).hexdigest() == DIGEST
    records = csv.reader(payload.decode("ascii").splitlines())
    assert next(records) == ["m", "field", "step_velocity"]
    rows = [tuple(map(int, row)) for row in records]
    assert [m for m, x, v in rows] == list(range(-M, M+1))
    assert max(abs(x) for row in rows for x in row[1:]) <= 2*S
    assert sum(x for _, x, _ in rows) > 0
    return [x for _, x, _ in rows], [v for _, _, v in rows]


def write(filename, header, rows):
    with (HERE/filename).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert series.S == oneleft.S == singlezero.S == S
    assert series.M == oneleft.M == singlezero.M == M
    assert series.P == oneleft.P == singlezero.P == 18
    oneleft.constants()
    field, speed = launch()
    coarse = refined = G >> 45
    peak = G >> 42
    valid_coarse = valid_refined = True
    steps, cuts, errors, boxes, axis, misses = [], [], [], [], [], []
    for n in range(1, 161):
        w, cubic, density = series.propose(field, speed)
        assert w[:2] == [field, speed]
        step = oneleft.ledger(n, w, cubic, density, coarse, refined)
        steps.append(step)
        e0, e1, e2, _, cap, coarse, refined = step[3:]
        if valid_coarse and (cap != 1 or 256*coarse >= G):
            misses.append(("first coarse failure", n))
            valid_coarse = False
        if valid_refined and (cap == 0 or 256*refined >= G):
            misses.append(("first refined failure", n))
            valid_refined = False
        peak += coarse - (-(e0+e1+64*e2)*G//(512*S**3))
        factors = singlezero.weights(w)
        leaves = singlezero.cover(n, w, coarse, *factors[:2])
        boxes.extend(leaves)
        errors.append((n, coarse, peak, *factors, len(leaves), sum(1-x[-1] for x in leaves)))
        values = [sum(row) for row in w]
        moments = [sum(m*x for m, x in enumerate(row, -M)) for row in w]
        axis.append((values, moments))
        field = list(map(sum, zip(*w)))
        speed = [sum(j*x for j, x in enumerate(col)) for col in zip(*w)]
        if n in (48, 160):
            velocity = [8*x for x in speed]
            cuts.extend((n, m, a, v) for m, (a, v) in enumerate(zip(field, velocity), -M))
            available = ([coarse] if valid_coarse else [])+([refined] if valid_refined else [])
            oneleft.outcome(n, field, velocity, min(available, default=None), misses)
        if n % 20 == 0:
            print("405 tested", n, "of 160 steps and", len(boxes), "rectangles", flush=True)
    assert len(steps) == len(errors) == 160 and len(cuts) == 770
    write("steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", steps)
    write("endpoint.csv", "n m field velocity", cuts)
    write("boxes.csv", "n i j l r real40 imag40 clear", boxes)
    if 10**5*coarse >= G:
        misses.append("coarse error forecast")
    if 10**4*peak >= G:
        misses.append("characteristic forecast")
    if len(boxes) >= 50000:
        misses.append("leaf count")
    count = sum(row[9] for row in errors)
    signs = axis[0][0][0] > 0 > sum(axis[47][0])
    if count and signs:
        errors = singlezero.fill_hull(errors, boxes, axis, misses)
    else:
        if not count:
            misses.append("empty box")
        if not signs:
            misses.append("reference signs")
        errors = [(*row, 0, 0, 0, 0, 0, 0, 0) for row in errors]
    write("errors.csv", "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48",
          errors)
    print("405 coarse and peak bounds in units of 2^-96", coarse, peak)
    print("405 unresolved rectangles", count)
    print("405 misses", misses)


if __name__ == "__main__":
    main()
