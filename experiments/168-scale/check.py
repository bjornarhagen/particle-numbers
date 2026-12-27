"""Audit the binary transfer bound with independent scalar recursions."""
import csv
from fractions import Fraction as F
from math import ceil, isqrt, lcm
from pathlib import Path
from runpy import run_path
import sys


if not __debug__:
    raise SystemExit("Run without -O.")
HERE = Path(__file__).resolve().parent
Q = 2**128
PI = F(22, 7)
MASS = [F(x, 4) for x in (2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24)]


def path(study, file):
    if study == 153:
        staged = HERE/file.replace(".csv", "153.csv")
    else:
        staged = HERE/("replay156.py" if file == "check.py" else file)
    original = "153-odd" if study == 153 else "156-persist"
    return staged if staged.exists() else HERE.parent/original/file


def rows(file):
    csv.field_size_limit(1000000)
    with file.open(newline="") as stream:
        yield from csv.DictReader(stream)


def margins():
    term, series = F(1), F(0)
    for i in range(31):
        series += term
        term *= F(10, i+1)
    energy = F(897, 1000)
    multiplier = F(7, 2000)
    gap = F(700, 22000)+F(1, 10**6)
    start = (energy+gap+multiplier*(F(237, 250)+F(1, 2)))/(1-multiplier/2)
    expected = {
        "short": (F(5, 32), F(7, 40)),
        "radius": ((12*1024+1)*F(1, 1024**2), F(1, 64)),
        "long": (F(1, 512), F(1, 50)),
        "protected": (energy, F(909, 1000)),
        "amplitude": (12+F(1, 512), 13),
        "initial": (4*PI*27**2*(F(2, 9)*F(181, 462)-F(1, 81)), 700),
        "decay": (22000, series),
        "cubic": (2*PI*13/512**3, F(1, 10**6)),
        "cross_square": (4*PI/1024**2, multiplier**2),
        "smooth": (energy, F(237, 250)**2),
        "energy": (start, F(939, 1000))}
    for row in rows(HERE/"bounds.csv"):
        x, y = expected.pop(row["name"])
        assert F(row["left"]) == x < y == F(row["right"]), row
    assert not expected

    attempts = [row for row in rows(path(153, "attempts.csv"))
                if row["input"] == "exact" and row["status"] == "covered"]
    assert len(attempts) == 1
    row = attempts[0]
    assert row["id"] == "2" and row["polygon"] == "-1"
    floor = F(int(row["floor40"]), 2**40)
    derivative = F(int(row["derivative"]), 2**64)
    assert floor-2*derivative/int(row["points"])-F(1, 32) > F(7, 40)
    target = list(rows(path(156, "targets.csv")))[-1]
    assert target["id"] == "2" and target["step"] == "208"
    assert int(target["margin"])*4096 > 5*2**80
    assert 4*PI*(F(int(target["root80"]), 2**80)+F(6, 4096))**2 < energy


def source153():
    result = []
    for row in rows(path(153, "steps.csv")):
        if row["id"] != "2":
            continue
        coeff = list(map(int, row["coefficients"].split()))
        assert len(coeff) == 65*13 and int(row["step"]) == len(result)+1
        norm = sum(map(abs, coeff))+2**61
        integral = F(int(row["residual"]), 32000*2**192)
        result.append((F(0), F(norm*norm, 2**128), integral))
    assert len(result) == 48
    return result


def source156(full):
    verify = run_path(str(path(156, "check.py")))["full_bounds"] if full else None
    result = []
    volume = lcm(*range(1, 50))*2**248
    for extension in (False, True):
        location = HERE/"propagation.csv" if extension else path(156, "steps.csv")
        for row in rows(location):
            if not extension and row["id"] != "2":
                continue
            step = int(row["step"])
            assert step == len(result)+1
            U, V, I = (int(row[k]) for k in ("upper", "lower", "integral"))
            assert 0 <= V <= U <= 36*2**160 and I >= 0
            result.append((F(max(V-2**154, 0), 2**160), F(U+2**154, 2**160), F(I, volume)))
            if step >= 208:
                values = list(map(int, row["coefficients"].split()))
                assert len(values) == 17*257 and max(map(abs, values)) <= 16*2**80
                a = [values[257*i:257*(i+1)] for i in range(17)]
                if extension:
                    assert a[0] == wave and a[1] == slope
                    if full:
                        assert verify(a, 128, 16, 16, 2**80) == (U, V, I), step
                        if not step % 16:
                            print("168 full residual through", step//16, flush=True)
                wave = list(map(sum, zip(*a)))
                slope = [sum(i*x for i, x in enumerate(c)) for c in zip(*a)]
        assert len(result) == (320 if extension else 208)
    return result


def upper(x):
    return F(ceil(x*Q), Q)


def build(case, base):
    if case == 153:
        H, alpha, L, eps, gain = 32, F(61, 2000), 2*PI, F(1, 8), 63
    else:
        H, alpha, L, eps, gain = 16, F(1, 4), 8*PI, F(1, 1024), 27
    roots = {}
    for m in MASS:
        x = 1/(m*m)+L/(2*m)
        low = isqrt(int(x*Q*Q))
        roots[m] = F(low+int(low**2 < x*Q*Q), Q)
    paths = {}
    for name in ("forward", "symmetric"):
        intervals = []
        for a, b, cost in base:
            if name == "symmetric":
                a, b, cost = (1-eps)**2, (1+eps)**2, F(0)
            top = 1+alpha**2-a
            bottom = 1+alpha**2-3*b
            free = upper(max(abs(top), abs(bottom))/H)
            multipliers = {}
            for m in MASS:
                bound = max(abs(top+m*m), abs(bottom+m*m))
                z = max(F(0), (bound-2*m*alpha)/(16*m*H))
                assert z < 1
                multipliers[m] = upper(((1+z)/(1-z))**4)
            intervals.append((upper(cost), free, multipliers))
        paths[name] = intervals

    def assess(n, slots, kind):
        masses = MASS if kind != "fixed" else [F(3, 2)]
        if kind == "coarse":
            span = F(9)
        else:
            span = (1+(F(1, 2*slots) if slots else 0))/4 if slots else F(1, 4)
        for name, steps in paths.items():
            amplitude = upper(gain*L*span/n)
            y = {m: F(0) for m in masses}
            ratios = {m: [max(F(1), m/r) for r in masses] for m in masses}
            for step, (res, force, growth) in enumerate(steps, 1):
                inc = res+upper(amplitude*force)
                trial = {}
                for m in masses:
                    best = min(c*y[r] for c, r in zip(ratios[m], masses))
                    trial[m] = upper(growth[m]*(upper(best)+inc))
                if amplitude+min(trial[m]*roots[m] for m in masses) >= eps:
                    return name, step
                y = trial
                amplitude = upper(amplitude*H/(H+alpha))
        return "pass", 0
    return assess


def audit(full, details):
    margins()
    sources = {153: source153(), 156: source156(full)}
    main = iter(rows(HERE/"coverage.csv"))
    control = iter(rows(HERE/"controls.csv"))
    for case, ref in sources.items():
        test = build(case, ref)
        for slots in (1, 2, 8, 0):
            sizes = {}
            for method in ("adaptive", "fixed", "coarse", "sample"):
                if method == "sample" and not slots:
                    continue
                row = next(main if method == "adaptive" else control)
                assert (int(row["case"]), int(row["M"])) == (case, slots)
                if method == "adaptive":
                    passed = int(row["first"])
                    if passed:
                        assert F(row["span"]) == F(1, passed)
                        assert F(row["full"]) == F(slots+1 if slots else 1, (slots or 1)*passed)
                        assert int(row["joint"]) == max(2304, passed)
                    else:
                        assert row["span"] == row["full"] == row["joint"] == ""
                else:
                    assert row["method"] == method
                    passed = int(row["pass_size"])
                sizes[method] = passed
                failed = int(row["failed"])
                if method == "sample":
                    assert (passed, failed) in ((576, 0), (0, 576))
                else:
                    assert not passed % 36 and 0 <= passed <= 36*2**64
                    assert failed == (passed-36 if passed else 36*2**64)
                if passed:
                    assert test(passed, slots, method) == ("pass", 0), row
                if failed:
                    name, step = test(failed, slots, method)
                    assert step > 0 and (name, step) == (row["mask"], int(row["step"])), row
                else:
                    assert row["mask"] == ("pass" if method == "sample" else "none")
                    assert row["step"] == "0"
            if details:
                n = sizes["adaptive"]
                print("168", case, "M", slots, sizes,
                      "smaller than fixed", bool(n and n < sizes["fixed"]),
                      "tenfold", bool(n and 10*n <= sizes["coarse"]), flush=True)
    assert next(main, None) is next(control, None) is None
    print("168 verified 8 coverage tests and 22 controls",
          "including extension products" if full else "conditional on extension bounds")


if __name__ == "__main__":
    audit("--replay" in sys.argv, "--details" in sys.argv)
