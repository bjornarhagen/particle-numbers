"""Audit 293 with integer arithmetic on every time step."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt, lcm
from pathlib import Path

BASE = Path(__file__).resolve().parent
S = 1 << 80
UNIT = 1 << 128


def prior(reference, name):
    src = BASE.parent / {156: "156-persist", 167: "167-power"}[reference] / (name+".csv")
    if not src.is_file():
        src = BASE / f"{name}{reference}.csv"
    with src.open(newline="") as f:
        return [r for r in csv.DictReader(f) if r["id"] == "2"]


def constants():
    length = F(176, 7)
    assert length/2 < 13 and 3*7+1 == 22 and 22*4 == 88
    for r2 in (0, 49):
        assert max(abs(F(17, 16)-k*r2) for k in (1, 3)) < 147
    assert 13 > 4 and F(13*88, 2**24) < F(1, 2000)
    assert 6+F(5, 4096)+F(1, 2000) < 7
    assert length*F(937, 1000) < (5-F(1, 2000))**2
    assert F(939-937, 1000)**2 > 2*F(1, 1000)**2

    def cube(w):
        return w*w*w.conjugate()

    # Exact small integer components. Four points per variable for the cubic.
    for a in range(-1, 3):
        for b in range(-1, 3):
            for c in range(-1, 3):
                y, z = complex(a, b), complex(0, c)
                linear = (a*a+b*b)*z + 2*b*c*y
                rest = c*c*y + 2*b*c*z + c*c*z
                assert cube(y+z) == cube(y)+linear+rest


def launches():
    # Compare the real sine and cosine coefficients directly.
    for s, c in ((0, 1), (1, 0), (F(4, 5), F(3, 5))):
        assert c*c+s*s == 1

        def wave(a, b):
            return (2*c, 2*s, a*(c*c-s*s)-2*b*s*c, 2*a*s*c+b*(c*c-s*s))

        bases = {wave(1, 0): -1, wave(-1, 0): 1, wave(0, 1): 0, wave(0, -1): 0}
        assert len(bases) == 4
        for base, answer in bases.items():
            for h in [0, F(1, 2**33), F(1, 2**31)]:
                z = wave(h, 0)
                observed = (*base[:2], base[2]+z[2], base[3]+z[3])
                compatible = [w for test, w in bases.items()
                              if sum((a-b)**2 for a, b in zip(observed, test)) <= F(2, 2**64)]
                assert compatible == ([] if h == F(1, 2**31) else [answer])
            for k in (2**40, 2**80, 2**120):
                extra = F(k, 4*2**42)
                assert extra*extra/2 == F(k*k, 32*2**84)
                energy = 2*(sum(x*x for x in base)+extra**2)
                assert energy == 4*(F(5, 2)+F(k*k, 32*2**84))


def energy(root, y, j):
    # Integrate the polynomial multiplying exp(-t/2) by its moments.
    d = F(1, 2**j)
    c, m = 147*d*(1+1144*d), 147*88*d*d
    work = sum(v*factorial(n)*2**(n+1)
               for n, v in enumerate([c*c, 2*c*m, m*m]))
    upper = (F(root, S)+F(6*y, UNIT))**2 + work
    return upper*88/7


def compare(stored, reference, details):
    last = 192 if reference == 156 else 160
    target, = [r for r in prior(reference, "targets") if int(r["step"]) == last]
    root = 1 + isqrt((int(target["J"])-1) >> 164)
    assert root == int(target["root80"])
    if reference == 156:
        assert int(target["margin"]) > 5 << 68
    else:
        assert F(target["energy_upper"]) < F(939, 1000)

    steps = prior(reference, "steps")[:last]
    assert len(steps) == last
    values = {j: 1 << 96 for j in range(12, 49)}
    # j=0 checks the earlier unperturbed launch without an extra source.
    values[0] = 0
    passes = []
    residual_den = (1 << 120)*lcm(*range(1, 50))
    for i, row in enumerate(steps):
        assert int(row["step"]) == i+1
        lo, hi = int(row["lower"]), int(row["upper"])
        residual_num = int(row["integral"])
        assert 0 <= lo <= hi <= 36*S*S and residual_num >= 0
        rate = max(0, (165 << 154)-lo, 3*hi-(257 << 154))
        base = 384*S*S
        assert rate < base
        grow, divisor = (base+rate)**4, (base-rate)**4
        for j, previous in list(values.items()):
            src_den = (256 << (2*j))*65**i
            src_num = 147*(16*(1 << j)+88*(i+208)) << (6*i+128) if j else 0
            num = (previous*residual_den+residual_num)*src_den + src_num*residual_den
            den = residual_den*src_den*divisor
            y = (num*grow+den-1)//den
            values[j] = y
            if j == 0:
                assert y == int(row["Y128"])
                continue
            if y >= UNIT >> 12:
                outcome, millionths = "norm", ""
            elif i+1 == last:
                upper = energy(root, y, j)
                outcome = "pass" if upper*1000 < 937 else "energy"
                millionths = str(-((-upper.numerator*10**6)//upper.denominator))
                if outcome == "pass":
                    passes.append(j)
            else:
                continue
            expected = [str(i+1), str(y), millionths, outcome]
            assert stored.pop((reference, j)) == expected, (reference, j, expected)
            del values[j]
    assert list(values) == [0]
    assert 42 in passes and 24 not in passes
    assert passes == list(range(min(passes), 49))
    if details:
        print(f"{reference} checked {last} archived steps. First passing j = {min(passes)}")


def verify(details):
    constants()
    launches()
    with (BASE/"bounds.csv").open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == ["reference", "j", "step", "Y128", "energy_millionths", "status"]
        records = {}
        for number, j, *fields in data:
            key = int(number), int(j)
            assert key not in records
            records[key] = fields
    assert len(records) == 74
    for number in (156, 167):
        compare(records, number, details)
    assert not records
    print("293 checked 74 bounds and launch controls using the saved 156 and 167 estimates")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
