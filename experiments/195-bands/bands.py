"""Bound launch bandwidth on a certified RMS ball. Use python run.py 195."""
import csv
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
EARLY, LATE = F("4.8707084490"), F("4.8707084492")
TEST = 3*10**18


def read(name):
    path = HERE/(name+".csv")
    if not path.is_file():
        directory = {"steps": "156-persist", "nodes": "183-slips", "stability": "189-perturb"}
        path = HERE.parent/directory[name]/path.name
    csv.field_size_limit(10**6)
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, headers, table):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(headers.split())
        out.writerows(table)


def constants():
    step, = [r for r in read("steps") if (r["id"], r["step"]) == ("2", "78")]
    data = list(map(int, step["coefficients"].split()))
    assert len(data) == 257*17
    a = b = c = 0
    for i, v in enumerate(data):
        j, k = divmod(i, 257)
        k -= 128
        a += j*(j-1)*abs(v)
        b += j*abs(k*v)
        c += abs(v)*k**2
    nodes = {r["test"]: r for r in read("nodes")}
    assert all(r["passed"] == "1" for r in nodes.values())
    assert F(nodes["velocity"]["upper"]) < F("-.377")
    s = F(nodes["slope"]["lower"])
    assert F(".120") < s < F(".121")
    return s, F(a, 2**80), F(b, 2**80), F(c, 2**80)


def trial(record, params):
    s, m20, m11, m02 = params
    p = int(record["power"])
    delta = F(1, 2**p)
    if not int(record["passed"]):
        return (p, 0, *([""]*7)), [("earlier_failure", p, int(record["steps"]), 208,
                                  int(int(record["steps"]) < 208))]
    x, t = F(record["X"]), F(record["T"])
    d = F(record["D"])
    assert d == delta+F(2385, 4)*F(record["E"])+F(728, 10**15)
    assert 0 < x < F(4, 129) and 0 < t
    assert F(77, 16) < EARLY-t < LATE+t < F(78, 16)
    assert F("4.870") < EARLY-t and LATE+t < F("4.871")
    assert F("1.2") < (EARLY-t)/4 < (LATE+t)/4 < F("1.22")
    assert F("1.2")-F("1.2")**3/6 > F(".9")
    assert F(99, 70)**2 > 2
    lam = 256*m20*t+4*m11*(x+t)+m02*x/16
    rho = F(99, 70)*(d-delta+F("1e-10"))+lam
    damping = 1/sum(((EARLY-t)/4)**j/factorial(j) for j in range(21))
    assert rho < s and 0 < damping < 1
    b = (s-rho)/damping
    factor = (b/delta)**2
    count = ceil(factor)-1
    coarse = ceil((factor-1)/2)-1
    sharp = ceil(factor-F(19, 18))-1
    no_decay = ceil(((s-rho)/delta)**2-F(19, 18))-1

    assert count < factor <= count+1 and 2*coarse+1 <= count < 2*coarse+3
    assert sharp+F(19, 18) < factor <= sharp+1+F(19, 18)
    far = max(abs(F(5, 2)*(EARLY-t)-F(88, 7)), abs(F(5, 2)*(LATE+t)-12))
    tests = [("sparse", F(10, 9), 2-far**2), ("damping", 10*no_decay, sharp)]
    if p == 32:
        tests.extend([
            ("covers", TEST, sharp+1),
            ("stress", sharp, 31*10**17),
            ("simple", coarse, TEST),
            ("cap400", F(".4"), b),
            ("cap405", F(".405"), b),
        ])
    return ((p, 1, damping, rho, b, count, coarse, sharp, no_decay),
            [(name, p, x, y, int(x < y)) for name, x, y in tests])


def run():
    params = constants()
    rows = read("stability")
    assert [int(t["power"]) for t in rows] == list(range(28, 45))
    results, controls = [], []
    for r in rows:
        item, checks = trial(r, params)
        results.append(item)
        controls.extend(checks)
    save("thresholds", "power usable C rho B M K_simple K_joint K_no_decay", results)
    save("controls", "test power left right passed", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
