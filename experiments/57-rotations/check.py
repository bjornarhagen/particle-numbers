"""Reconstruct the prespecified tests from saved scalar histories."""
from collections import defaultdict
import csv
from itertools import product
from math import atan2, isclose, isfinite, pi, sqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
KEY = "h dt radial halfwidth speed left right offset".split()
SPEEDS = .28, .52
GRIDS = .5, .25
CUTOFFS = 44, 55, 66


def case(b, h=.5, right=-1, offset=0, left=1, wide=False):
    return h, .4*h, (72 if wide else 56), (128 if wide else 104), b, left, right, offset


def rows(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            data = {k: float(v) for k, v in row.items()}
            assert all(map(isfinite, data.values()))
            yield tuple(data[k] for k in KEY), data


def load():
    keys = {case(b, h, r, n) for b, h, r, n in product(SPEEDS, GRIDS, (-1, 1), range(3))}
    keys.update(case(b, h, 0) for b, h in product(SPEEDS, GRIDS))
    keys.update(case(b, wide=True) for b in SPEEDS)
    keys.update(case(b, left=-1, right=1) for b in SPEEDS)
    starts = list(rows("starts.csv"))
    history = defaultdict(list)
    for key, row in rows("history.csv"):
        history[key].append(row)
    assert len(starts) == 32
    assert history.keys() == dict(starts).keys() == keys
    return dict(starts), history


def contact(start):
    a = complex(start["before_re"], start["before_im"])
    b = complex(start["after_re"], start["after_im"])
    return a+(b-a)*start["fraction"]


def audit(key, start, rows):
    h, dt, radius, width, b, left, right, offset = key
    assert [r["time"] for r in rows] == list(range(0, (173 if b == .28 else 95), 2))
    assert isclose(start["omega"], .95121105987397, rel_tol=1e-10)
    assert start["tick"].is_integer() and 0 <= start["fraction"] < 1
    assert abs((start["tick"]+start["fraction"])*dt-24/b) < 1e-11
    advance = start["omega"]*(24/b-24*b)/sqrt(1-b*b)
    assert abs(start["phi_l"]+left*advance) < 1e-11
    assert abs(start["phi_r"]+right*advance-offset*pi/2) < 1e-11
    first = rows[0]
    assert all(first[k] == 0 for k in ("sinkl", "sinkr", "transfer", "defect", "work"))
    assert abs(first["ql"]-110*left) <= 2.2
    assert abs(first["qr"]-110*right) <= 2.2
    if left == -right:
        assert abs(first["ql"]+first["qr"]) < .22
    assert first["slab4"] < .001*first["total"]
    q_error = e_error = work = 0
    for row in rows:
        assert 0 <= row["slab4"] <= row["slab8"] <= row["total"]
        assert row["pos"] >= 0 >= row["neg"]
        ql = row["ql"]+row["sinkl"]-first["ql"]
        qr = row["qr"]+row["sinkr"]-first["qr"]
        assert abs(row["ql"]+row["qr"]-row["pos"]-row["neg"]) < 1e-9
        q_error = max(q_error, abs(ql+qr), abs(ql+row["transfer"]), abs(qr-row["transfer"]))
        assert row["energy"] > 0 and row["work"] >= work
        work = row["work"]
        e_error = max(e_error, abs(row["half"]+work-row["defect"]-first["half"]))
        for side, sign in (("l", -1), ("r", 1)):
            z, rho, power, q = (row[side+k] for k in "zrpq")
            assert 0 < z*sign < width-24 and 0 < rho < radius-16
            assert z/h % 1 == rho/h % 1 == .5
            assert power >= 0 and row["neg"]-1e-10 <= q <= row["pos"]+1e-10
    assert q_error < 1.1e-6 and e_error < 1.1e-6
    return q_error, e_error


def conjugation(starts, history):
    for speed in SPEEDS:
        k = case(speed)
        c = case(speed, left=-1, right=1)
        assert abs(contact(starts[k]).conjugate()-contact(starts[c])) < 1e-10
        for orig, rev in zip(history[k], history[c]):
            for field in "energy half work defect total slab4 slab8 lz lr lp rz rr rp".split():
                assert abs(orig[field]-rev[field]) < 1e-9
            for field in "ql qr sinkl sinkr transfer lq rq".split():
                assert abs(orig[field]+rev[field]) < 1e-9
            assert max(abs(orig["pos"]+rev["neg"]), abs(orig["neg"]+rev["pos"])) < 1e-9


def overlap(rows):
    return max(t["slab8"] for t in rows)/rows[0]["total"]


def outgoing(rows, cutoff):
    first = rows[0]
    if overlap(rows) <= .25:
        return "weak"
    # A lone cloud must reach the right. Each successful pair needs a fixed
    # sign order over the final three samples.
    sides = "lr" if first["right"] else "r"
    signs = set()
    for r in rows[-3:]:
        for side in sides:
            if abs(r[side+"z"]) < 12 or r[side+"p"] < .08 or abs(r[side+"q"]) < cutoff:
                return "fail"
        signs.add("".join("+" if r[s+"q"] > 0 else "-" for s in sides))
    if len(signs) != 1:
        return "fail"
    order, = signs
    valid = ("+",) if sides == "r" else ("++",) if first["left"] == first["right"] else ("+-", "-+")
    return order if order in valid else "fail"


def challenges(history, details):
    """Additional checks on the reference observations after unblinding."""
    for h in GRIDS:
        trials = [r for k, r in history.items() if k[0] == h]
        drift = max(abs(z["energy"]+z["work"]-r[0]["energy"])/r[0]["energy"]
                    for r in trials for z in r)
        raw = max(abs(z["energy"]-r[0]["energy"])/r[0]["energy"]
                  for r in trials for z in r)
        if details:
            print("Spacing, maximum raw and work-corrected relative energy changes", h, raw, drift)
        assert drift < (.004 if h == .5 else .001)
    for b in SPEEDS:
        wide, base = (history[case(b, wide=w)][-1] for w in (True, False))
        assert abs(wide["lq"]-base["lq"]) < .00005
        for h, n in product(GRIDS, range(3)):
            rows = history[case(b, h, -1, n)]
            assert min(r["ql"] for r in rows) > 73.97
            assert all(abs(r["ql"]+r["qr"]) < 1e-9 and abs(r["lq"]+r["rq"]) < 1e-9
                       for r in rows)
            # Try all post-contact three-sample windows instead of just the last.
            ends = [r["time"] for i, r in enumerate(rows) if r["time"]-4 >= 24/b
                    and outgoing(rows[:i+1], 55) in {"+-", "-+"}]
            assert ends == (list(range(132, 173, 2)) if b == .28 else [])
            if details:
                print("Speed, spacing, phase index, final Q left, max and final transfer, "
                      "passing windows", b, h, n, rows[-1]["ql"], max(z["transfer"] for z in rows),
                      rows[-1]["transfer"], len(ends))


def main(details):
    starts, history = load()
    errors = [audit(k, starts[k], rows) for k, rows in history.items()]
    conjugation(starts, history)
    challenges(history, details)
    if details:
        print("Max balance errors Q, energy", *map(max, zip(*errors)))
        print("Speed, spacing, isolated center amplitude and phase in radians")
        for b, h in product(SPEEDS, GRIDS):
            v = contact(starts[case(b, h, 0)])
            print(b, h, abs(v), atan2(v.imag, v.real))
        print("Key, best central power fraction, outgoing at Q=44/55/66, final z, peak powers and ball charges")
        for k, rows in history.items():
            print(k, round(overlap(rows), 4), *(outgoing(rows, q) for q in CUTOFFS),
                  *(round(rows[-1][f], 5) for f in "lz rz lp rp lq rq".split()))
    for q in CUTOFFS:
        outcomes = {k: outgoing(rows, q) for k, rows in history.items()}
        robust = {r: [] for r in (-1, 1)}
        for b, r, n in product(SPEEDS, (-1, 1), range(3)):
            orders = {outcomes[case(b, h, r, n)] for h in GRIDS}
            if (r, n) == (-1, 0):
                orders.add(outcomes[case(b, wide=True)])
            if len(orders) == 1 and orders.isdisjoint({"fail", "weak"}):
                robust[r].append((b, n, next(iter(orders))))
        singles = sum(outcomes[case(b, h, 0)] == "+" for b, h in product(SPEEDS, GRIDS))
        assert singles == 4
        for k, result in outcomes.items():
            _, _, _, _, b, left, right, n = k
            if right == 0:
                expected = "+"
            elif left == right:
                expected = "++" if b == .28 or (n == 2 and q <= 55) else "fail"
            else:
                expected = ("+-" if left == 1 else "-+") if b == .28 else "fail"
            assert result == expected, (k, q, result)
        if details:
            print("At Q =", q, "single controls", singles, "of 4. Robust pairs", robust)
        if q == 55:
            print(f"57   32 charge and energy histories. Outgoing singles {singles}/4, "
                  f"robust pairs opposite {len(robust[-1])}/6, same {len(robust[1])}/6")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable validation")
    main("--details" in sys.argv)
