"""381. Recalculate the bounds, optionally repeating the complete streamed proof."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from math import floor, ceil
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import twomovies


HERE = Path(__file__).resolve().parent
audit = twomovies.load("audit351.py", "351-pulses", "check.py")
Q, Y = 2**224, 2**128
assert audit.Q == Q and audit.Y == Y and audit.S == 2**116


def inputs():
    path = HERE/"masks378.csv"
    if not path.is_file():
        path = HERE.parent/"378-screenwaves"/"masks.csv"
    with path.open(newline="") as handle:
        row = next(csv.DictReader(handle))
    b = "011101001101100100000111"
    assert [row[key] for key in ("pair", "l", "d", "bits")] == ["1", "0", "17", b]
    masks = []
    for label, shifts in (("C", (0, 1, 17)), ("D", (0, -17, -1))):
        text = "".join(b[((j-shifts[j % 3])//3) % 24] for j in range(72))
        assert text == row[label] and text.count("1") == 36
        masks.append(text)
    assert tuple(masks) == twomovies.WORDS
    return masks


def cameras(masks):
    full = 2**72-1

    def rotations(word):
        n = int(word, 2)
        return [((n << i)+(n >> (72-i))) & full for i in range(72)]

    x, y = map(rotations, masks)
    assert y[0] not in x and y[0] not in rotations(masks[0][::-1])

    def counts(binary):
        segments = [full]
        for marks in binary:
            segments = [b for a in segments for b in (a & ~marks, a & marks)]
        out = list(map(int.bit_count, segments))
        assert sum(out) == 72
        return out

    best = None
    adjacent = []
    for j in range(72):
        assert counts((x[0], x[j])) == counts((y[0], y[j]))
        for i in range(72):
            a, b = [counts((v[0], v[i], v[j])) for v in (x, y)]
            diff = [left-right for left, right in zip(a, b)]
            value = diff[7]
            assert sum(map(abs, diff)) == 8*abs(value)
            if i == 1:
                adjacent.append(value)
            item = (-abs(value), i, j, value)
            if best is None or item < best:
                best = item
    assert best == (-3, 2, 25, -3)
    assert F(72+4*abs(best[0]), 144) == F(7, 12)
    assert F(144+4*abs(best[0]), 288) == F(13, 24)
    j = min(range(72), key=lambda k: -abs(adjacent[k]))
    for k in range(1, 73):
        a, b = [Counter(t >> (72-k) for t in v) for v in (x, y)]
        assert sum(a.values()) == sum(b.values()) == 72
        differences = {n: a[n]-b[n] for n in (*a, *b) if a[n] != b[n]}
        if differences:
            assert k >= 3
            first = min(n for n in differences if n)
            score = F(1, 2)+F(sum(map(abs, differences.values())), 288)
            assert F(1, 2) < score <= 1
            return [j, adjacent[j], k, first, differences[first], score]
    raise AssertionError("identical rotation lists")


def pulse(sign):
    # Horner expansion in (1+sign*T_1)/2 for the rising or falling part.
    poly = [F(6)]
    for c in (-15, 10, 0, 0, 0):
        next_poly = [F(c)]+[F(0)]*len(poly)
        for k, a in enumerate(poly):
            next_poly[k] += a/2
            next_poly[k+1] += sign*a/4
            next_poly[abs(k-1)] += sign*a/4
        poly = next_poly
    poly = [32*x for x in poly]
    poly[0] -= 4
    return poly+[0]*43


def check_shape(parts):
    assert len(parts) == 5
    for j, line in enumerate(parts):
        assert len(line) == (49 if j else 25)
        if j not in (2, 3):
            assert line == [-4]+[0]*(len(line)-1)
            continue
        rise = j == 2
        coeff = audit.powers(line[:6])
        ends = tuple(sum(a*x**k for k, a in enumerate(coeff)) for x in (-1, 1))
        assert ends == ((-4, 28) if rise else (28, -4))
        derivative = [k*a for k, a in enumerate(coeff) if k]
        assert derivative == [t*(1 if rise else -1) for t in (30, 0, -60, 0, 30)]
        # The derivative is ±30(1−x²)² with double zeros at both joins.
        assert audit.mean(coeff) == 12
        assert audit.mean(audit.squares(coeff)) == 1024*F(181, 462)-112
    assert F(12-4, 2) == 4


def constants():
    p = audit.scaled_pi()
    values = [audit.integer(audit.scale((p, p+1), 1, 288)),
              audit.integer(audit.scale((p*p, (p+1)**2), 1, 4*36**2*Q))]
    for degree in (24, 48):
        values.extend(audit.maps(degree, p))
    flat = [-4]+[0]*48
    parts = [flat[:25], flat, pulse(1), pulse(-1), flat]
    check_shape(parts)
    try:
        check_shape([parts[i] for i in (0, 1, 3, 2, 4)])
    except AssertionError:
        pass
    else:
        raise AssertionError("reversed pulse")
    for part in parts*2:
        for x in part:
            a, b = sorted((p*F(x, 36), (p+1)*F(x, 36)))
            values.append(audit.integer((floor(a), ceil(b))))
    return p >> 104, values


def read(file, columns, count):
    with (HERE/file).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == columns.split()
        data = list(reader)
    assert len(data) == count and all(len(row) == len(columns.split()) for row in data)
    return data


def main(replay, details):
    if not __debug__:
        raise SystemExit("Enable assertions.")
    masks = inputs()
    extra = cameras(masks)
    p, setup = constants()
    assert twomovies.calibrate() == (p, setup)
    h, upper = F(p, 36*2**120), F(p+1, 36*2**120)
    raw = read("layers.csv", "m n nodes E cubic U H B0 B1 B2 radius128 F128 Y128 mass4", 1010)
    layers = [list(map(int, row)) for row in raw]
    raw = read("endpoint.csv", "m j k P_re P_im A_re A_im B_re B_im left_re left_im right_re right_im",
               42048)
    terminal = [list(map(int, row)) for row in raw]
    decisions = read("decisions.csv", "m sqrtJ128 energy128 Y128 winding j adjacent K word delta score", 2)
    assert all(352800 <= row[2] <= 435744 for row in layers)
    audit.MASK = masks[0]
    audit.controls(layers[:505], h, upper)
    checks = {"adjacent": extra[1] != 0, "length": extra[2] == 3}
    points = iter(terminal)
    if details:
        print("381 cameras", extra, flush=True)
    for m, mask in enumerate(masks, 1):
        audit.MASK = mask
        segment = layers[(m-1)*505:m*505]
        bootstrap = audit.ledger(m, segment, h, upper)
        root, winding, disks = audit.terminal(m, points, h)
        y = segment[-1][12]
        energy = audit.energy_bound(root, y, h)
        assert decisions[m-1] == list(map(str, [m, root, energy, y, winding, *extra]))
        checks[m, "turn"] = bootstrap and disks and winding == (0, 1)[m-1]
        checks[m, "barrier"] = bootstrap and F(energy, Y) < F(939, 1000)
        checks[m, "energy"] = bootstrap and F(energy, Y) < F((6, 79)[m-1], 100)
        checks[m, "error"] = bootstrap and F(y, Y) < F(1, 40000)
        checks[m, "tight"] = bootstrap and F(y, Y) < F(1, 10**8)
        if details:
            print("381", m, "peak radius", max(r[10] for r in segment)/Y,
                  "peak defect", max(r[11] for r in segment)/Y,
                  "root J", root/Y, "Y", y/Y, "energy", energy/Y, "polygon", winding,
                  "protected", checks[m, "barrier"] and disks, flush=True)
    assert next(points, None) is None
    if replay:
        rebuilt, traces = twomovies.stream(setup, masks, reverse=True)
        assert rebuilt == [row[:10] for row in layers] and traces == terminal
    print("381", "full replay" if replay else "conditional on raw maxima, joins and traces",
          "checked 1,010 layers, 42,048 trace coefficients and both decisions")
    print("Forecast misses", [key for key, hit in checks.items() if not hit])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true",
                        help="Verify all cells again with alternate arithmetic in a scratch build")
    args = parser.parse_args()
    main(args.replay, args.details)
