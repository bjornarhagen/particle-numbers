"""Independent rational, polynomial and gap checks for the low-gain obstruction."""
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import sys


if not __debug__:
    raise SystemExit("Checks require assertions.")
HERE = Path(__file__).resolve().parent


def data(name, fields):
    with (HERE/(name+".csv")).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == fields.split()
        for row in rows:
            assert len(row) == len(fields.split())
            yield row


def analytic_identities():
    # Exact polynomial integration on a half-slot and on the kernel support.
    a = [10, -15, 6]
    assert sum(Q(x, i+4) for i, x in enumerate(a)) == Q(1, 2)
    assert sum(Q(x*y, i+j+7) for i, x in enumerate(a)
               for j, y in enumerate(a)) == Q(181, 462)
    assert Q(35, 16)*sum(Q((-1)**i*comb(3, i), 2*i+1) for i in range(4)) == 1
    # Integrating x^4(1-x)^4/(1+x²) leaves a polynomial minus 4/(1+x²).
    poly = [4, 0, -4, 0, 5, -4, 1]
    assert [a+b for a, b in zip(poly+[0, 0], [0, 0]+poly)] == [4, 0, 0, 0, 1, -4, 6, -4, 1]
    assert sum(Q(x, i+1) for i, x in enumerate(poly)) == Q(22, 7)
    # With U=x+iy, both forms of 4 times the nonlinear contribution
    # are polynomials of degree at most four per variable.
    for x in range(-2, 3):
        for y in range(-2, 3):
            r = x*x+y*y
            dot = (x-1)*x+y*y
            assert 2*dot*(1-r)+(1-r)**2 == (1-r)*((x-1)**2+y*y)
    # With m=min |w|, R=max |w|, two paths each cost at least
    # R²−m² in variation. Integrating g(t)t/4 gives T²/24.
    assert (Q(1, 2)-Q(1, 3))/4 == Q(1, 24)
    assert Q(7, 5)**2 < 2 < Q(3, 2)**2


def series(x, n):
    term = Q(1)
    for j in range(n+1):
        yield term
        term *= x/(j+1)


def bounds():
    analytic_identities()
    cap, threshold = Q(28, 25), Q(921, 1000)
    T = Q(9, 10)
    norm2 = 2*T*(cap-threshold)
    assert Q(24, 25)**2 > norm2/24
    term = list(series(Q(2, 3), 9))
    eps, grad = Q(1, 10**6), Q(11, 10000)
    c = Q(6, 5)
    checks = {
        "time": (cap*(24+T*T)/(24+T*T+6*T), threshold),
        "variation": (2*norm2*cap, (Q(24, 25)**2-norm2/24)**2),
        "lower": (threshold, Q(939, 1000)-Q(3, 2)*Q(1, 100)),
        "anchor": (cap, 6*(c*c-1)**2),
        "upper": (cap, Q(7, 5)*((8-c**3)/3-(2-c))),
        "primitive": (Q(72*22, 7), 240),
        "source": (Q(17, 16)+3*Q(201, 100)**2, 16),
        "two": (sum(term)+term[-1]/14, 2),
        "close": (Q(240, 2**32), eps),
        "exp8": (2900, sum(series(Q(8), 18))),
        "characteristics": (Q(1, 2900)*(3+Q(2049, 4)*eps), grad),
        "potential": (Q(401, 100), 5),
        "comparison": (Q(44, 7)*(2*grad**2+25*eps*eps), Q(1, 250)**2),
        "smooth": (threshold, Q(24, 25)**2),
        "binary": (Q(241, 250)**2, Q(939, 1000)),
    }
    for name, x, y in data("bounds", "name left right"):
        a, b = checks.pop(name)
        assert Q(x) == a < b == Q(y), name
    assert not checks


def gains(detail):
    table = data("gains", "unit value raw_squared runs_per_block comparison pulse static protected")
    score = Counter()
    for label, amounts in (("raw", [2100, 2200, 2201, 2235, 2400, 2410, 2800, 2900, 3000, 27000]),
                           ("rms", [2200, 2235])):
        for amount in amounts:
            for count in [0, 2]:
                unit, g, raw2, freq, upper, pulse, static, protected = next(table)
                assert unit == label and Q(g) == Q(amount, 1000) and Q(freq) == Q(count, 9)
                velocity2 = Q(2, 9)*Q(181, 462)-Q(1, 81)
                x = Q(raw2)
                assert (x if unit == "raw" else x*velocity2) == Q(g)**2
                assert Q(pulse) == Q(88, 7)*x*velocity2
                var = Q(1, 9)-Q(freq)/12-Q(2, 9)**2
                assert Q(upper) == Q(22, 7)*x*var
                assert int(static) == int(1000*Q(upper) < 939)
                assert int(protected) == int(25*Q(upper) <= 28 and x <= 9)
                score[label, amount, count] = (int(static), int(protected))
                if detail:
                    print("163", unit, g, freq, "E", float(Q(upper)), "static", static, "dynamic", protected)
    assert next(table, None) is None
    assert score["raw", 2200, 0] == (1, 1)
    assert score["raw", 2201, 0] == (0, 1)
    assert score["raw", 2400, 0] == (0, 1)
    assert score["raw", 2410, 0] == (0, 0)
    assert score["raw", 2800, 2] == (0, 1)
    assert score["raw", 2900, 2] == (0, 0)
    assert all(v == (0, 0) for k, v in score.items() if k[0] == "rms")


def masks(details):
    rows = data("masks", "N family runs count peak mean_square")
    total = 0
    for n in (9, 18, 27):
        marks = 2*n//9
        # With a mark fixed at 0, enumerate all positive compositions
        # of n−marks into marks parts, then add one to each part.
        rooted = Counter()
        for cuts in combinations(range(1, n-marks), marks-1):
            R = sum(b-a > 1 for a, b in zip((0,)+cuts, cuts+(n-marks,)))
            rooted[R] += 1
        assert set(rooted) == set(range(1, marks+1))
        for r in range(1, marks+1):
            size, label, runs, count, peak, mean = next(rows)
            assert (int(size), label, int(runs)) == (n, "isolated", r)
            assert rooted[r] == comb(marks, r)*comb(n-2*marks-1, r-1)
            assert int(count)*marks == n*rooted[r] and Q(peak) == Q(1, 2)
            assert Q(mean) == Q(1, 9)-Q(r, 12*n)
            total += int(count)
            if details:
                print("163 masks", n, r, count, mean)
        size, label, runs, count, peak, mean = next(rows)
        assert (int(size), label, runs, count) == (n, "adjacent", "", "1")
        # For a contiguous run the average is one on length marks−2,
        # with one linear ramp of length two at either end.
        assert Q(peak) == 1 and n*Q(mean) == marks-2+Q(4, 3)
        assert 3*Q(11, 5)**2*(Q(mean)-Q(4, 81)) > Q(28, 25)
    assert next(rows, None) is None
    return total


if __name__ == "__main__":
    verbose = "--details" in sys.argv
    bounds()
    gains(verbose)
    print("163 verified 15 margins, 24 gain comparisons,", masks(verbose), "isolated masks and three controls")
