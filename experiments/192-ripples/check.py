"""Independent integer and rational checks for the ripple construction."""
import argparse
import csv
from fractions import Fraction as R
from pathlib import Path


ROOT = Path(__file__).resolve().parent
A = 2**80
EPS = R("1e-6")
GAINS = list(map(R, ["-1", "0", "1/4", "2/5", "21/50", "1/2", "1", "2"]))


def read(name, fallback=""):
    here = ROOT/(name+".csv")
    if fallback and not here.exists():
        here = ROOT.parent/fallback/here.name
    csv.field_size_limit(1000000)
    with here.open(newline="") as source:
        return list(csv.DictReader(source))


def expm(x):
    # Horner for the exponential partial sums, including a geometric tail at degree 21.
    assert 0 <= x <= 2
    low, high = R(1), 1/(1-x/22)
    for j in range(21, 0, -1):
        if j != 21:
            low = 1+x*low/j
        high = 1+x*high/j
    return 1/high, 1/low


def elementary():
    steps = [r for r in read("steps", "156-persist") if r["id"] == "2"]
    assert [int(r["step"]) for r in steps] == list(range(1, 209))
    kept = [r for r in read("attempts", "156-persist") if r["id"] == "2"]
    for label in ("32", "exact"):
        test, = [v for v in kept if v["input"] == label]
        assert test["step"] == "208" and test["status"] == "permanent"
    nodes = {w["test"]: w for w in read("nodes", "183-slips")}
    records = read("boxes", "183-slips")
    assert sorted((int(r["step"]), int(r["chart"])) for r in records) == [
        (k, j) for k in range(1, 209) for j in [0, 1]]
    assert all(int(r["unresolved"]) == 0 for r in records)
    margin = min(int(r["margin80"]) for r in records)
    a = list(map(int, steps[77]["coefficients"].split()))
    assert len(a) == 17*257
    xx, xt, dt = 0, 0, 0
    for j, value in enumerate(a):
        order, mode = divmod(j, 257)
        mode -= 128
        xx += abs(value)*mode**2
        xt += abs(value*mode*order)
        dt += abs(value)*order
    face = R(xx, 32768*A)+R(13, 10**14)
    h = R(1, 2**344)
    tau = h*2**287
    discrepancy = R(2, 10**10)+h*(64+8192+12*65536)+4096*tau+R(7, 2)*h*tau
    gain_d = expm(R(48707084492, 4*10**10))[0], expm(R(48707084490, 4*10**10))[1]
    tests = {
        "s_min": (R(12, 100), R(nodes["slope"]["lower"])),
        "s_max": (R(nodes["slope"]["upper"]), R(121, 1000)),
        "d_min": (R(295, 1000), gain_d[0]), "d_max": (gain_d[1], R(297, 1000)),
        "gap": (7*EPS, R(margin, A)),
        "start": (R(1, 1000), R(sum(a[:257]), A)-face),
        "stop": (R(sum(a), A)+face, R(-1, 1000)),
        "real_t": (R(nodes["strip_time_max"]["upper"])+R(xt, 8*A), R(-28, 100)),
        "imag_x": (R(1, 20), R(nodes["strip_angle_min"]["lower"])/4),
        "xx": (R(xx, 16*A)+R(2, 10**7), 1),
        "t": (R(16*dt, A)+R(1, 10**10), 1),
        "xt": (R(4*xt, A), 1),
        "e2": (7, R(109, 15)),
        "pulse_second": (2*(8+1024+216+8), 4096),
        "rms_coefficient": (400, 600),
        "rms_squared": (25*h, R(1, 4**32)),
        "force": (148+R(1, 16), 149),
        "kernel": (149, 169),
        "correction": (15496*3**169, 2**284),
        "position": (2+R(1, 2**60), 3),
        "derivative": (5811, 8192),
        "real_change": (8192+R(3, 4), 8193),
        "all_other_boxes": (3*h, 7*EPS),
        "end_signs": (3*h, 1000*EPS),
        "monotone_time": (R(-28, 100)+8193*h, R(-1, 4)),
        "time_control": (11+8193*h, 12),
        "scaled_width": (60, 64),
        "atan": (R(1, 129), R(3*256**2-1, 128*3*256**2)),
        "inside": (64*h, R(4, 129)),
        "scaled_time": (8192+2**286, 2**287),
        "graph_derivative": (33024, 65536),
        "separation": (h*(65+tau), 1),
        "graph_error": (discrepancy, EPS),
    }
    records = read("scales")
    assert len(records) == len(tests) == len(set(tests) & {r["test"] for r in records})
    for r in records:
        x, y = tests[r["test"]]
        assert R(r["lower"]) == x and R(r["upper"]) == y, r
        assert int(r["passed"]) == (x < y), r
    return all(x < y for x, y in tests.values())


def limit(n, entries):
    # Expand z*product(z^2-k^2). At its roots only the numerator is differentiated.
    numerator = [0, 1]
    for k in range(n, 0, -1):
        prev = numerator
        numerator = [0, 0]+prev
        for i, c in enumerate(prev):
            numerator[i] -= k*k*c
    assert sorted(R(a["left"]) for a in entries) == list(range(-n, n+1))
    for row in entries:
        z = int(row["left"])
        assert int(row["right"]) == z and row["D_lower"] == row["D_upper"] == ""
        value = diff = 0
        for c in numerator[::-1]:
            diff = z*diff+value
            value = z*value+c
        den = 1
        for k in range(1, n+1):
            den *= z*z+k*k
        assert value == 0 and R(diff, den) == R(row["derivative"]) != 0
        assert int(row["result"]) == (-1)**(n-abs(z)+1) == (-1 if diff > 0 else 1)


def chi(j):
    if j == 256:
        return 0, 0
    x = R(j*j, 256*256-j*j)
    if x > 2:
        return 0, R(1, 7)
    return expm(x)


def bump(a, entries):
    assert len(entries) == 256
    labels = []
    for j, row in enumerate(sorted(entries, key=lambda r: R(r["left"]))):
        assert (R(row["left"]), R(row["right"])) == (R(j, 256), R(j+1, 256))
        products = [a*d*k for d in [R(295, 1000), R(297, 1000)]
                    for k in [chi(j)[1], chi(j+1)[0]]]
        low, high = R(120, 1000)-max(products), R(121, 1000)-min(products)
        assert R(row["D_lower"]) == low and R(row["D_upper"]) == high
        if a > 0:
            change = R(2*j*j*256**2, (256**2-j*j)**2)*min(products)
            assert R(row["derivative"]) == low+change
        else:
            assert row["derivative"] == ""
        if high < -EPS:
            state = "negative"
        elif low > EPS:
            state = "positive"
        elif a > 0 and low+change > EPS:
            state = "increasing"
        else:
            state = "unknown"
        assert state == row["result"]
        labels.append(state)
    if set(labels) == {"positive"}:
        return 1, "", ""
    if set(labels) != {"negative", "positive", "increasing"}:
        return None, "", ""
    l = labels.index("increasing")
    r = labels.index("positive")
    if not all(x == ("negative" if i < l else "increasing" if i < r else "positive")
               for i, x in enumerate(labels)):
        return None, "", ""
    return 3, str(R(l, 256)), str(R(r, 256))


def verify(detail):
    ok = elementary()
    roots, counts = read("roots"), read("counts")
    expected = {("limit", n) for n in [*range(13), 32]} | {("bump", a) for a in GAINS}
    assert len(counts) == len(expected)
    assert {(r["case"], R(r["parameter"])) for r in roots} == expected
    assert {(r["case"], R(r["parameter"])) for r in counts} == expected
    for row in counts:
        key = row["case"]
        param = R(row["parameter"])
        entries = [r for r in roots if r["case"] == key and R(r["parameter"]) == param]
        left = right = ""
        if key == "limit":
            n = int(param)
            limit(n, entries)
            total = 2*n+1
        else:
            total, left, right = bump(param, entries)
            ok &= total == (1 if param <= R(2, 5) else 3)
            if detail:
                print("192", param, total, left, right)
            if param == 1:
                ok &= total == 3 and R(3, 5) < R(left) < R(right) < R(4, 5)
        assert row["outer_left"] == left and row["outer_right"] == right
        fields = [row[k] for k in ("total", "positive", "negative", "signed")]
        assert fields == ([""]*4 if total is None else list(map(str, [total, total//2, total//2+1, -1])))
    print("192 verified", len(roots), "root tests. All bounds and forecasts", "pass" if ok else "not met")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--details", action="store_true")
    verify(ap.parse_args().details)
