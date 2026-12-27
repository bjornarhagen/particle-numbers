"""504. Independent checks of bounds, scalar reports and inverse brackets."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def load_equations():
    original = ROOT.parent/"499-array"/"check.py"
    file = original if original.exists() else ROOT/"replay499.py"
    spec = spec_from_file_location("wave499_products", file)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


s = load_equations()
ERR = Q(1, 10**28)


def bounds():
    s.bounds()
    H = Q(".0001")
    z = Q(".401")
    top = Q(".4")+Q(".25")*H
    field = top+Q("1.045")*H
    assert field < z
    discrepancy = Q(".000345")+(Q("1.0133")/2+Q(".45"))*H/2+field*H/6
    assert discrepancy < Q(".0004")

    # Uniform derivative bounds on the slightly longer time interval.
    T = Q(".101")
    assert 1-T/2+T*T/8-T**3/48 > Q(".95")
    assert Q("3.14") < Q(s.PI, s.DEN) and Q("3.14") > 30*T
    assert Q(".475")+T/6 < Q(".492")
    assert Q("1.003")+Q(".492")*T*T < Q("1.01")
    assert top+(1+T*Q(".45")+Q("1.01")/4)*H < z
    assert 1/(1-Q(".025")) < Q("1.026")
    cost = Q(".0004")+Q("1.026")*(4*z*Q(".00002")+2*Q(".0002"))
    assert cost < Q(".00085")

    # Monotonicity in the small, intermediate and high frequency ranges.
    assert (1-Q(".0133"))**2-Q("1.06")*Q(".005") > Q(".96")
    assert (1-z*z/6)*Q(".96")/Q("1.06") > Q("1.06")*H*H/3
    for old, new in [(".088", ".087"), (".18", ".179")]:
        assert (1-H*H/6)*Q(old)-Q("2.045")*H*H/3 > Q(new)
    assert (Q(".647")+Q(".0461")+Q(".0133"))**2 < Q(1, 2)
    assert Q(".647")*(1-z*z/6)-z*z/3 > Q(".179")
    assert Q(".00085")/Q(".087")+Q(".00001") < Q(".00979")
    assert Q(".185")+Q(".0025")+Q(".00979") < Q(".2")
    assert Q(".131")+Q(".0025")+Q(".00979") < Q(".144")
    assert Q(".25")+Q(".00085")/Q(".179")+Q(".00001") < Q(".256")

    # Ordinary reports, then the separate large-error ambiguities.
    assert Q(".0004")+Q(".000005001") < (1+(Q(".1")-H)/4)*Q(".0004")
    change = Q(".0004")+Q(".2")*Q("1.0133")+Q(1, 10**9)
    assert change < Q(".204") < 2*Q(".103")
    angular = Q(".801")
    assert Q(".4")*(1-H) >= Q(".3999")
    assert Q(".8")*(1+H) < angular
    # Divide numerator of derivative bound by N², denominator by N.
    small = Q("1.045")*H
    lower = Q(".3999")**2*(1-angular**2/2)-2*small*Q(".4")-small**2
    assert lower > Q(".26")*(Q(".4")+small)
    assert 1/(1-H*H/4) < Q("1.01")
    assert Q("1.01")**2/4 < Q(".26")
    assert Q(".26")*(1-H) > Q(".204")


@lru_cache(None)
def evaluate(N, p):
    assert Q(".15") <= p <= Q(2*N, 5)+Q(1, 4)
    a = p/N
    assert 0 < a < Q(".401")
    _, sine = s.trig(a)
    # Sine error below 1e-68. Multiplying it by m²/a
    # costs at most 1e-68*N*(p+1.045)^2/p < 1e-32.
    assert N*(p+Q("1.045"))**2/p < 10**36
    return s.estimate(p)*(sine/a)**2


def cases(tests):
    ceilings = [10**4, 10**6, 10**12, 10**18]
    if tests:
        pos = [1, 2, 5, 13, 34, 144, 1597, *ceilings]
        grid, tags = 3, ["pure", "+two", "-two", "+three", "-three"]
    else:
        pos = [0, 1, 5, 10**12]
        grid, tags = 4, ["+two", "-two"]
    for n in pos:
        for tag in tags:
            for bias in (-5000, 0, 5000):
                yield max(n, 10000), n, "", grid, tag, bias
    if not tests:
        for N in ceilings:
            yield N, N-1, str(N), 2, "opposite", 0
            yield N, N-1, str(N), 3, "large", 0
        yield 10000, 0, "1", 3, "zero_one", 0


def replay(tests, details):
    path = ROOT/("tests.csv" if tests else "controls.csv")
    with path.open(newline="") as stream:
        table = csv.DictReader(stream)
        header = ("N n other sites profile bias_nano r0 r1 r2 r3 q0 q1 q2 q3 "
                  "first answer plain").split()
        assert table.fieldnames == header
        rows = list(table)
    trials = list(cases(tests))
    assert len(rows) == len(trials) == (165 if tests else 33)
    first_wrong = pairs = 0
    plain_values = []
    for row, entry in zip(rows, trials):
        N, n, other, sites, tag, bias = entry
        assert len(row) == len(header)
        assert (int(row["N"]), int(row["n"]), row["other"], int(row["sites"]),
                row["profile"], int(row["bias_nano"])) == entry
        if tag == "large":
            assert n == N-1 and int(other) == N
            # Reference slope midway between the two pure profiles.
            slopes = [Q(2*N-1, 5)]*sites
        else:
            slopes = s.shape(n, tag, sites)
        estimates = []
        for i, p in enumerate(slopes):
            r = int(row["r"+str(i)])
            q = Q(int(row["q"+str(i)]), 10**6)
            value = evaluate(N, p)
            assert Q(r-bias, 10**9)**2+ERR < value < Q(r-bias+1, 10**9)**2-ERR
            target = Q(r, 10**9)**2
            assert evaluate(N, q)+ERR < target < evaluate(N, q+Q(1, 10**6))-ERR
            estimates.append(q)
        for i in range(sites, 4):
            assert row["q"+str(i)] == row["r"+str(i)] == ""
        first = s.score(estimates[0], sites)
        answer = s.score(sum(estimates)/sites, sites)
        assert (first, answer) == (int(row["first"]), int(row["answer"]))
        if other:
            pairs += 1
            assert len(set(estimates)) == 1 and answer in (n, int(other))
        else:
            assert answer == n
        if tests:
            assert (first != n) == (tag in ("+two", "-two"))
            first_wrong += int(first != n)
        if n == N and tag == "pure" and bias == 0:
            plain = int(row["plain"])
            target = Q(int(row["r0"]), 10**9)**2
            # Count boundaries occur on the exact millionth grid,
            # so bracketing m at both ends checks the rounded count.
            lo, hi = Q(2*plain-1, 5), Q(2*plain+1, 5)
            assert s.estimate(lo)+s.ERR < target < s.estimate(hi)-s.ERR
            assert 100*plain <= 98*n
            plain_values.append((N, plain))
        else:
            assert row["plain"] == ""
        if details and (other or tag == "pure" and not bias):
            print("ceiling", N, tag, n, other, "estimate", answer)
    if tests:
        assert first_wrong == 66 and len(plain_values) == 4
        if details:
            print("Ignoring sinc", plain_values)
    else:
        assert pairs == 9
    print("504", path.name, len(rows), "rows checked,", pairs, "ambiguous pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    bounds()
    replay(True, args.details)
    replay(False, args.details)
