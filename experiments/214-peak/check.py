"""Independent analytic bounds, Lagrange checks and walk inversion."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name, source=None, alias=None):
    path = HERE/((alias or name)+".csv")
    if not path.exists() and source is not None:
        path = HERE.parent/source/(name+".csv")
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def data(name, source, alias=None, **filters):
    record, = [r for r in read(name, source, alias) if
               all(r[k] == str(v) for k, v in filters.items())]
    lo, hi = Q(record["lower"]), Q(record["upper"])
    assert lo <= hi
    return lo, hi


def costs(details):
    ledger = {}
    for row in read("costs"):
        k = row["test"], int(row["power"]), Q(row["parameter"])
        assert k not in ledger
        ledger[k] = row

    def compare(name, values, limit, power=0, param=0):
        r = ledger.pop((name, power, param))
        a = Q(r["upper"])
        x = max(values)
        assert (a*2**192).denominator == 1 and a-Q(1, 2**192) < x <= a
        assert Q(r["target"]) == limit and int(r["passed"]) == (x < limit)
        if details and power == 0:
            print(name, float(a), "below", float(limit), x < limit)
        return x < limit

    def node(test):
        return data("nodes", "183-slips", test=test)
    k, v, s = map(node, ("curvature", "velocity", "slope"))
    p = data("bounds", "209-curvature", quantity="P", pieces=8, edges=2)
    d = data("constants", "196-cap", item="d")
    det = data("controls", "199-imaginary", "tangent_controls", slabs=16, moving=1)
    a, b = [data("slopes", "199-imaginary", slabs=16, moving=1, test="B", freq=f)
            for f in (0, 4)]
    assert max(v) < 0 and max(p) < 0 and min(s) > 0 and min(d) > 0 and min(det) > 0
    compare("curvature", [(x*z-2*y)/(2*w) for x, y, z, w in product(p, k, s, v)], 0)
    compare("conversion", [-x/(2*y) for x, y in product(p, v)], 0)
    assert 2*71**2 > 100**2
    compare("half_squared", [(y*y+Q(71, 100)*x*x)/r**2 for x, y, r in product(a, b, det)], Q(9, 10)**2)
    compare("background_peak", [(abs(x)+abs(y))/r for x, y, r in product(a, b, det)], 2)
    compare("matched", [abs((4*x-2*y*z)/r) for x, y, z, r in product(k, p, s, d)], Q("5.6"))
    compare("flattened", [x/y for x, y in product(s, d)], Q("0.5"))
    anchor = Q("5.8")
    test = Q(1, 16)
    compare("combined", [Q("5.6")+test/2], anchor)
    compare("peak", [anchor+test*(1+2*test)], 6)
    compare("norm", [Q("0.91")+Q(1, 16)], 1)
    compare("symbolic_cutoff", [anchor**2*Q(6, 5)*(1+Q(10, 2**28))/2**16], Q(1, 1024))
    failures = []
    for j in list(range(1, 17))+[32, 64]:
        for key, u in (("cutoff", 14+4*j), ("half_length", 13+4*j), ("slower", 14+2*j)):
            m = 1 << u
            norm = Q(29**2*4**j*(6*m*m+60), 25*20*m**3)
            status = compare(key, [norm], Q(1, 2**(2*j+10)), j, m)
            if status != (key == "cutoff"):
                failures.append((j, key))
    for u, v in product([1, 2], range(1, 4)):
        result = compare("power", [Q(v, 2)], u, u, Q(v, 2))
        assert result == (2*u-v > 0)
    assert not ledger
    print("214 budget ledger passes. Cutoff mismatches", failures)


@lru_cache(maxsize=None)
def weights(n, j):
    # Lagrange derivatives at j+1/2 via a logarithmic derivative of the node product.
    z = Q(j)+Q(1, 2)
    base, logder, poly = Q(1), Q(0), z
    for t in range(-n, n+1):
        diff = z-t
        base *= diff
        logder += 1/diff
        if t > 0:
            poly *= (z-t)*(z+t)/(z*z+t*t)
    derivative = []
    for t in range(-n, n+1):
        denom = factorial(n+t)*factorial(n-t)*(-1)**(n-t)
        derivative.append(base*(logder-1/(z-t))/((z-t)*denom))
    return z, derivative, poly


def words(n):
    if n < 7:
        for mask in range(1 << (2*n+1)):
            if mask.bit_count() == n:
                yield "".join("+" if x == "1" else "-" for x in f"{mask:0{2*n+1}b}")
    else:
        yield "+"*n+"-"*(n+1)
        yield "-"*(n+1)+"+"*n
        yield "-+"*n+"-"


def high(label):
    partial = [0]
    for s in label:
        partial.append(partial[-1]+(1 if s == "+" else -1))
    assert partial[-1] == -1
    return max(partial)


def check(row):
    n = int(row["n"])
    order = list(map(int, row["labels"].split()))
    labels = list(range(-n, n+1))
    assert sorted(order) == labels
    sign = {j: "+" if (n-j)%2 else "-" for j in labels}
    word = row["word"]
    assert word == "".join(sign[j] for j in order)
    assert int(row["peak"]) == high(word)
    for symbol in "+-":
        assert [j for j in order if sign[j] == symbol] == [j for j in labels if sign[j] == symbol]
    coefficients = list(map(Q, row["polynomial"].split()))
    assert len(coefficients) == len(labels)
    ranks = [order.index(j)+1 for j in labels]
    # Synthetic identity expansion in z,F,L′. H=(20 z/3 - 5F + λ L′)/ρ.
    assert Q(3, 40)*Q(20, 3) == Q(1, 2) and -Q(3, 8)+Q(3, 40)*5 == 0
    modified = {}
    for j in labels:
        assert sum(c*j**k for k, c in enumerate(coefficients)) == order.index(j)+1
        z, w, p = weights(n, j)
        dl = sum(a*b for a, b in zip(ranks, w, strict=True))
        assert dl == sum(k*c*z**(k-1) for k, c in enumerate(coefficients) if k)
        f = Q(5, 12)*(z-p/2**32)
        h = 2**12*(Q(20, 3)*z-5*f+dl/2**32)
        assert -z/2+Q(3, 40)*(h/2**12+5*f) == Q(3, 40)*dl/2**32
        # Multiply all times by 15·2^32 and discard the same constant.
        modified[j] = 3*(order.index(j)+1)-10*2**32*j*j
    assert int(row["reversal_nontrivial"]) == (order[::-1] != order)
    altered = "".join(sign[j] for j in sorted(labels, key=modified.get))
    assert row["no_curvature"] == altered and int(row["changed_peak"]) == high(altered)
    return high(altered)


def main(details):
    costs(details)
    expected = {(n, s) for n in [*range(7), 12, 32] for s in words(n)}
    count = len(expected)
    misses = 0
    for row in read("walks"):
        expected.remove((int(row["n"]), row["word"]))
        misses += check(row) > 0
    assert not expected
    print("214 walks", count, "positive peaks after removing curvature cancellation", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    main(args.details)
