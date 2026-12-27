"""503. Compare both sides of each decision by exact rational squaring."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


S = 10**9
NS = [0, 1, 2, 3, 4, 5, 7, 13, 34, 144, 1000, 10**6, 10**12, 10**18]


def compare(a, b, x):
    """Sign of sqrt(a) - sqrt(b) - x, with exact inputs."""
    assert a >= 0 and b >= 0
    if x < 0:
        return -compare(b, a, -x)
    t = a-b-x*x
    if t < 0:
        return -1
    diff = t*t-4*b*x*x
    return (diff > 0)-(diff < 0)


def down(a, b=0):
    lo, hi = -1, 1
    while compare(a, b, F(lo, S)) < 0:
        lo *= 2
    while compare(a, b, F(hi, S)) >= 0:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if compare(a, b, F(mid, S)) >= 0:
            lo = mid
        else:
            hi = mid
    return lo


def constants():
    # Integrate after changing variables to z=1-s.
    def integral(power):
        return (1-F(9, 10)**(power+1))/(power+1)
    raw = F(17, 16)*integral(1)
    upper = raw-(integral(3)+integral(4))/2
    lower = raw-(5*integral(3)+2*integral(4)+integral(5))/8
    assert 1695 < 100000*lower < 100000*upper < 1701
    assert 966 < 1000*(1-upper)**2 < 1000*(1-lower)**2 < 967
    assert 20**2+21**2 == 29**2
    assert 96500000 < 9867**2-1495*500 < 10133**2+1495*500 < 103500000


def case(n, i):
    coverage = (70, 75, 100, 69, 100)[i-1]
    missing = F(100-coverage, 4*coverage)
    cap = F(207, 200) if coverage == 100 else F(1)
    extra = 345000+(35, 35, 200, 35, 210)[i-1]*100000
    assert 5*missing < 1 and 1 <= cap < F(17, 16)-missing**2
    if coverage >= 70:
        assert 28*missing <= 3
    lower = max(0, F(2*n, 5)-missing)**2
    upper = F(4*n*n, 25)+F(4*n, 5)*missing+F(1, 16)
    if n < 3:
        left, right = (966+965*lower)/F(1000), (967+1035*upper)/F(1000)
    else:
        left, right = 1+lower, 1+upper
        extra += 45000000
    differences = [(cap+F((2*n+1)**2, 25), right)]
    if n:
        differences.append((left, cap+F((2*n-1)**2, 25)))
    gap = min(down(*values) for values in differences)-extra
    verdict = int(all(compare(a, b, F(extra, S)) > 0 for a, b in differences))
    return [i, n, down(left)-extra, down(right)+extra, gap, verdict]


def arc_bound():
    q = sum(4*F((-1)**j, (2*j+1)*d**(2*j+1)) for d in (2, 3) for j in range(40))
    # pi/4 = arctan(1/2) + arctan(1/3), alternating remainder.
    def price(x):
        return F(345, 10**6)+F(10133, 10**4)*F(2, 5)*(x/40)**2
    a, b = price(q), price(q+F(8, 81*2**81))
    assert -(a*S//-1) == -(b*S//-1)
    return -(b*S//-1)


def verify(name, fields, expected):
    with Path(__file__).resolve().with_name(name).open(newline="") as source:
        rows = csv.reader(source)
        assert next(rows) == fields.split()
        for i, row in enumerate(expected, 2):
            got = next(rows)
            assert got == list(map(str, row)), (name, i, got, row)
        assert next(rows, None) is None


def audit(details):
    constants()
    tests = [case(n, i) for i in range(1, 6) for n in NS]
    controls, misses = [], []
    if [(i, n) for i, n, *_, verdict in tests if not verdict] != [(4, 1), (5, 0)]:
        misses.append("open")
    for index, n, a, b in ((1, 1, 300000, 600000), (3, 0, 600000, 900000)):
        ordered = sorted((row[4], row[1]) for row in tests if row[0] == index)
        margin, value = ordered[0]
        if not (a < margin < b and n == value and margin < ordered[1][0]):
            misses.append(("minimum", index))
        if details:
            print("503 case", index, "smallest margin in billionths",
                  margin, "at", value, "turns")
    required = arc_bound()
    if not 2800000 < required < 2900000:
        misses.append("short")
    for n in NS:
        squared = 1+F((2*n+1)**2, 25)
        controls.append([0, 1, 40, n, n+1, down(squared)-45000000,
                         45000000-down(0, squared), required])
    for coverage in (F(1), F(7, 10), F(3, 4)):
        for n in NS:
            lo = (n+1)*coverage.denominator
            hi = lo+coverage.denominator
            assert lo > 0 and all((count*coverage).denominator == 1 for count in (lo, hi))
            controls.append([1, coverage.numerator, coverage.denominator, lo, hi, 0, 0, 0])
    verify("tests.csv", "case n low high margin certified", tests)
    verify("controls.csv", "kind p q first second low high error", controls)
    if details:
        print("503 open cases", [(row[0], row[1]) for row in tests if not row[-1]])
        print("503 short arc error bound in billionths", required)
    print("503 checked", len(tests), "intervals and", len(controls), "controls")
    print("503 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
