"""Independent checks of the RMS-to-degree tests."""
import argparse
import csv
from fractions import Fraction as R
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name, source=""):
    csv.field_size_limit(10**6)
    path = HERE/(name+".csv")
    if source and not path.exists():
        path = HERE.parent/source/path.name
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def constants():
    step, = [r for r in read("steps", "156-persist") if r["id"] == "2" and r["step"] == "78"]
    values = list(map(int, step["coefficients"].split()))
    assert len(values) == 17*257
    tt, tx, xx = 0, 0, 0
    for j in range(17):
        for k in range(-128, 129):
            c = abs(values[j*257+k+128])
            tt += 256*j*(j-1)*c
            tx += 4*abs(k)*j*c
            xx += k*k*c
    nodes = {r["test"]: r for r in read("nodes", "183-slips") if r["passed"] == "1"}
    slope = R(nodes["slope"]["lower"])
    assert R(nodes["velocity"]["upper"]) < -R(377, 1000) < -slope
    assert R(120, 1000) < slope < R(121, 1000)
    return R(tt, 2**80), R(tx, 2**80), R(xx, 2**84), slope


def compare(record, prefix, checks, params):
    p = int(record["power"])
    assert int(prefix["power"]) == p and int(prefix["passed"]) == int(record["usable"])
    assert int(record["usable"]) == (p > 28)
    if p == 28:
        checks[p, "earlier_failure"] = int(prefix["steps"]), 208
        return
    tt, tx, xx, s = params
    delta = R(1, 2**p)
    x, t, e = (R(prefix[k]) for k in ("X", "T", "E"))
    lo, hi = R(48707084490, 10**10)-t, R(48707084492, 10**10)+t
    assert 0 < x < R(4, 129) and 0 < t
    assert R(77, 16) < R("4.870") < lo < hi < R("4.871") < R(78, 16)
    assert R(6, 5) < lo/4 < hi/4 < R(61, 50)
    assert R(61, 50)**2 < 2 and R(6, 5)-R(6, 5)**3/6 > R(9, 10)
    direct = e*(4*149+R(1, 4))+28*R(26, 10**15)
    assert R(prefix["D"]) == direct+delta
    assert 99**2 > 2*70**2
    rho = R(99, 70)*(direct+R(1, 10**10))+(tt+tx)*t+(tx+xx)*x
    assert 0 < rho < s and R(record["rho"]) == rho
    growth = 1
    for j in reversed(range(1, 21)):
        growth = 1+lo*growth/(4*j)
    assert growth > 1 and R(record["C"])*growth == 1
    cap = (s-rho)*growth
    assert cap == R(record["B"])
    count, simple, joint, uncapped = (int(record[f]) for f in ["M", "K_simple", "K_joint", "K_no_decay"])
    assert count*delta**2 < cap**2 <= (count+1)*delta**2
    assert (2*simple+1)*delta**2 < cap**2 <= (2*simple+3)*delta**2
    for k, margin in [(joint, cap), (uncapped, s-rho)]:
        assert (18*k+19)*delta**2 < 18*margin**2 <= (18*k+37)*delta**2
    theta = max(abs(5*t0/2-pi4) for t0 in [lo, hi] for pi4 in [12, R(88, 7)])
    checks[p, "sparse"] = R(10, 9), 2-theta**2
    checks[p, "damping"] = 10*uncapped, joint
    if p == 32:
        checks[p, "covers"] = 3*10**18, joint+1
        checks[p, "stress"] = joint, 31*10**17
        checks[p, "simple"] = simple, 3*10**18
        checks[p, "cap400"] = R(2, 5), cap
        checks[p, "cap405"] = R(81, 200), cap


def verify(detail):
    inputs = read("stability", "189-perturb")
    results = read("thresholds")
    assert list(range(28, 45)) == [int(r["power"]) for r in results]
    params = constants()
    comparisons = {}
    for record, prior in zip(results, inputs, strict=True):
        compare(record, prior, comparisons, params)
        if detail and int(record["usable"]):
            print("195", record["power"], "K", record["K_joint"], "cap", float(R(record["B"])))
    misses = []
    for row in read("controls"):
        key = int(row["power"]), row["test"]
        x, y = comparisons.pop(key)
        assert R(row["left"]) == x and R(row["right"]) == y
        assert int(row["passed"]) == (x < y)
        if x >= y:
            misses.append(key)
    assert not comparisons
    print("195 thresholds verified. Missed comparisons", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--details", action="store_true")
    verify(ap.parse_args().details)
