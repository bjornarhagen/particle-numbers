"""Independent replay of curvature intervals and signed-area comparisons."""
import argparse
import csv
from fractions import Fraction as R
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(file, where=None):
    p = HERE/f"{file}.csv"
    if where and not p.exists():
        p = HERE.parent/where/p.name
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def bounds(label, source):
    vals = {}
    for row in source:
        assert row[label] not in vals
        low, high = R(row["lower"]), R(row["upper"])
        assert low <= high
        vals[row[label]] = low, high
    return vals


def ray(records, m):
    low = high = R(0)
    for i in range(1, 78):
        for j in range(m):
            t, a, b, w = records.pop((m, i, j))
            assert t == (i-1+R(2*j+1, 2*m))/16 and 0 < w
            # Expand -(x±w)(y±w) at each of the four sign choices.
            changes = [-a*b+v*b*w+u*a*w-u*v*w*w for v in (-1, 1) for u in (-1, 1)]
            low += min(changes)
            high += max(changes)
    return low/(8*m), high/(8*m)


def verify_bounds(details):
    constants = bounds("item", read("constants", "196-cap"))
    nodes = bounds("test", read("nodes", "183-slips"))
    s, d = constants["s"], constants["d"]
    assert s == nodes["slope"] and constants["real_time"] == nodes["velocity"]
    k = [-x for x in nodes["curvature"][::-1]]
    v = [-x for x in nodes["velocity"][::-1]]
    assert min(k+v+list(s+d)) > 0
    data = {}
    for row in read("ray", "196-cap"):
        key = tuple(int(row[n]) for n in ("slabs", "step", "index"))
        assert key not in data
        data[key] = R(row["center"]), R(int(row["real40"]), 1<<40), R(int(row["imag40"]), 1<<40), R(row["error"])
    ledger = read("bounds")
    assert len(ledger) == 32
    for m in (1, 8):
        partial = ray(data, m)
        for edges in (1, 2):
            test = bounds("quantity", [row for row in ledger if (row["pieces"], row["edges"]) == (str(m), str(edges))])
            assert set(test) == {"partial", "tail", "P", "a", "c", "r", "root", "threshold"}
            assert test["partial"] == partial
            l = R(48707084492, 10**10)
            error = (l-R(77, 16))**2*R(220, 7*edges)
            assert test["tail"] == (-error, error)
            assert test["P"] == (partial[0]-error, partial[1]+error)
            p = [-x for x in test["P"][::-1]]
            assert p[0] > 0 and 2*k[0] > s[1]*p[1]
            assert test["a"] == ((s[0]*p[0]/2-k[1])/v[0], (s[1]*p[1]/2-k[0])/v[1])
            assert test["c"] == (-p[1]/(2*v[0]), -p[0]/(2*v[1]))
            rx, ry = test["r"]
            assert (rx, ry) == (2*k[0]/p[1]-s[1], 2*k[1]/p[0]-s[0])
            j, z = test["root"]
            unit = 2**48
            assert j > 0 and (j*unit).denominator == (z*unit).denominator == 1
            assert j*j <= rx*rx+s[0]**2 < (j+R(1, unit))**2
            assert (z-R(1, unit))**2 < ry*ry+s[1]**2 <= z*z
            lo, hi = test["threshold"]
            assert lo == (rx+j)/d[1] and hi == (ry+z)/d[0]
            if details:
                print("pieces", m, "edges", edges, "A†", float(lo), float(hi),
                      "above 2", lo > 2, "below 5/2", hi < R(5, 2))
            if (m, edges) == (8, 2):
                result = s, d, test["r"], test["c"], (-k[1]/v[0], -k[0]/v[1])
    assert not data
    return result


def verify_controls(s, d, r, c, free, details):
    ledger = {}
    for row in read("controls"):
        key = (row["test"], R(row["cap"]), *(int(row[k]) for k in ("ratio", "n", "j", "z")))
        assert key not in ledger
        ledger[key] = row
    results = {}

    def compare(key, values, want):
        row = ledger.pop(key)
        lo, hi = R(row["lower"]), R(row["upper"])
        unit = 2**64
        assert lo == R(floor(min(values)*unit), unit) and hi == R(ceil(max(values)*unit), unit)
        assert int(row["wanted"]) == want
        observed = "open" if lo <= 0 <= hi else "pass" if lo*want > 0 else "opposite"
        assert row["result"] == observed
        if observed != "pass":
            results[key[0],key[2],observed] = results.get((key[0],key[2],observed), 0)+1
        if details and key[0] in ("cap", "separation", "after_center"):
            print(key, float(lo), float(hi), observed)

    def triangle(amp):
        # Height of the triangle over a unit base equals the reciprocal
        # of the sum of reciprocal rising and falling slopes.
        def height(spatial, loss):
            x, y = loss*amp+spatial, loss*amp-spatial
            assert x > y > 0
            return 1/(1/x+1/y)
        return height(s[1], d[0]), height(s[0], d[1])

    for cap in (R(1), R(2), R(5, 2), R(3)):
        compare(("cap", cap, 0, 0, 0, 0), [u-t for u in triangle(cap) for t in r], 1 if cap > 2 else -1)
    peak = R(11, 4)
    depth = triangle(peak)
    for ratio in (2, 4, 16, 64):
        compare(("separation", peak, ratio, 0, 0, 0),
                [y-2*y/ratio-b for y in depth for b in r], 1)
    compare(("zero_conversion", 0, 0, 0, 0, 0), free, -1)
    for ratio in (2, 64):
        for n in (0, 1, 3, 10):
            radii = [0]+[ratio**j for j in range(2*n+1)]
            events = dict.fromkeys(range(-2*n-1, 2*n+2))
            events[0] = (1, 0, 0)
            areas = [R(0), R(0)]
            for i, x in enumerate(radii[1:], 1):
                orientation = -1 if i & 1 else 1
                for index, y in enumerate(depth):
                    areas[index] += orientation*(x-radii[i-1])**2*y/2
                values = [t*(a*x*x/2+y) for a in r for t in c for y in areas]
                worst = [y*(ratio-2)/ratio+orientation*a for y in depth for a in r]
                key = peak, ratio, n, i, x
                compare(("area", *key), areas, orientation)
                compare(("time", *key), values, -orientation)
                compare(("worst", *key), worst, 1)
                events[i] = events[-i] = orientation, min(values), max(values)
                assert all(y*orientation*2*ratio >= x*x*z*(ratio-2) for y, z in zip(areas, depth, strict=True))
            assert list(events) == list(range(-2*n-1, 2*n+2))
            assert len(events) == 4*n+3
            lower = upper = net = 0
            for j, (sign, t0, t1) in events.items():
                assert sign == (-1 if abs(j)%2 else 1)
                net += sign
                if not j or t1 < 0:
                    lower += sign
                    upper += sign
                elif t0 <= 0:
                    lower += min(sign, 0)
                    upper += max(sign, 0)
            assert net == -1 and upper <= 2*n+1
            if ratio == 64 and min(y*(ratio-2)/ratio-a for y in depth for a in r) > 0:
                assert lower == upper == 2*n+1
            compare(("after_center", peak, ratio, n, 0, 0), [lower, upper], 1)
            compare(("final", peak, ratio, n, 0, 0), [net], -1)
    assert not ledger
    print("209 curvature and triangle ledger verified. Nonpositive or unresolved tests", results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    verify_controls(*verify_bounds(args.details), args.details)
