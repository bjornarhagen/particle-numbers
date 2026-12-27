"""407. Compare explicit sign policies with the upper bound for blind prefixes."""
import csv
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
HEADERS = ("n k x x2 x3 control tilted", "n low high policy blocks success floor")
S = 10**12


def vector(x, y, den):
    assert x*x+y*y == den*den
    return F(x, den), F(y, den)


def rotate(old, step):
    """Forward update of all the potentially nonzero cosine coefficients."""
    if step == 2:
        u, v = vector(20, 21, 29)
    else:
        m = 2*(step-1)
        u, v = vector(m*m-1, 2*m, m*m+1)
    assert len(old) == step
    source = old+[F(0), F(0)]
    a, b = F(1), F(0)
    after = [F(1)]
    for i in range(1, step+1):
        a, b = a*u-b*v, b*u+a*v
        value = a*source[i]+b*(source[i-1]-source[i+1])/2
        assert -1 <= value <= 1 and a*a+b*b == 1
        after.append(value)
    return after


def mean(moments, *directions):
    """Multiply 1+xX+yY for each direction and integrate under the frame law."""
    poly = {(0, 0): F(1)}
    for x, y in directions:
        more = poly.copy()
        for (i, j), value in poly.items():
            more[i+1, j] = more.get((i+1, j), 0)+value*x
            more[i, j+1] = more.get((i, j+1), 0)+value*y
        poly = more
    total = F(0)
    for (i, j), value in poly.items():
        assert i+j <= 3
        if j == 0:
            total += value*moments[i]
        if j == 2:
            total += value*(moments[i]-moments[i+2])
    return total


def score(moments, tilt):
    e = (1, 0)
    a = b = c = e
    if tilt:
        a, b, c = vector(12, 5, 13), vector(4, -3, 5), vector(24, 7, 25)
    scores = []
    for h in [1, -1]:
        value = F(0)
        for candidate in [1, -1]:
            first = tuple(candidate*h*x for x in a)
            if candidate == h:
                value += 2*mean(moments, first, e)+mean(moments, first, (-1, 0), c)
            else:
                value += mean(moments, first, b, b)
        scores.append(value/8)
    assert scores[0] == scores[1] and F(1, 2) <= scores[0] < 1
    return scores[0]


def five():
    # Use E X^2=1/2 and E X^4=3/8 on the initial circle.
    second, fourth = F(1, 2), F(3, 8)
    mix = second-fourth
    confirmed = 1+3*second-mix
    results = []
    for x, y in [(0, 1), vector(5, 12, 13)]:
        success = F(1, 2)+(confirmed+x*mix+y*fourth+2*fourth)/8
        for h in (-1, 1):
            individual = F(0)
            for s in (-1, 1):
                for t in (-1, 1):
                    if s*t == h:
                        individual += (1+3*second)/8+(second+x*mix+y*fourth)/16
                    else:
                        individual += (second+fourth+2*fourth)/16
            assert individual == success
        results.append(success)
    assert results == [F(15, 16), F(391, 416)]
    return results


def policies(tests):
    rows = []
    harmonics = [F(1), F(1, 2)]
    for k in range(2, 12):
        harmonics = rotate(harmonics, k)
        if k < 3:
            continue
        z, x, a, b = harmonics[:4]
        x2, x3 = (z+a)/2, (3*x+b)/4
        moments = z, x, x2, x3
        control, tilt = (score(moments, option) for option in (False, True))
        assert control == F(1, 2)+(3*x-x3)/4
        rows.append((k+3, k, x, x2, x3, control, tilt))
    tests["six"] = rows[0][-1] > max(F(19, 20), rows[0][-2])
    signs = [(v > u)-(v < u) for *_, u, v in rows]
    tests["switch"] = signs[-1] < 0 and 0 not in signs and sum(
        x != y for x, y in zip(signs, signs[1:])) == 1
    return rows


def blind(n):
    low, high = 0, 0
    for j in range(1, n):
        square = S*S*comb(n-1, j-1)*comb(n-1, j)
        root = isqrt(square)
        low += root
        high += root+int(root*root != square)
    low = S//2+low//(1 << n)
    high = S//2-(-high//(1 << n))
    assert 0 < low <= high < S
    return low, high


def majority(p, r):
    return sum(comb(r, j)*p**j*(1-p)**(r-j) for j in range(r//2+1, r+1))


def thresholds(records, tests):
    rows, margins = [], []
    first = five()
    simple, p = [1-x for x in first]
    assert majority(p, 3) == F(748750, 71991296) < F(1, 96) < majority(simple, 3)
    assert majority(simple, 3) == F(46, 4096)
    for r in (3, 5):
        cap = (4+F(2, r//2+1))*p*(1-p)
        assert majority(p, r+2) <= cap*majority(p, r) < majority(p, r)/2
    for n in range(5, 45):
        low, high = blind(n)
        if n <= 14:
            blocks = 0
            a, b = first if n == 5 else records[n-6][-2:]
            rule, score = int(b > a), max(a, b)
            if n >= 6:
                tests["control", n] = (S*a < low if n == 6 else S*a > high)
        else:
            blocks = (n//5-1)//2*2+1
            assert blocks*5 <= n < (blocks+2)*5
            rule, score = 2, 1-majority(p, blocks)
            assert 4*n*(1-score) < 1
            if n in (22, 24):
                trial = S*(1-majority(simple, 3))
                tests["simple", n] = (trial > high if n == 22 else trial < low)
        floor = int(S*score)
        assert floor > high, ("unresolved", n)
        margins.append(floor-high)
        rows.append((n, low, high, rule, blocks, score, floor))
    tests["margin"] = all(r[4] == 3 for r, m in zip(rows, margins) if m == min(margins))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests = {}
    data = policies(tests)
    other = thresholds(data, tests)
    assert len(data) == 9 and len(other) == 40
    for name, header, values in zip(("policies", "thresholds"), HEADERS, (data, other), strict=True):
        with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(values)
        print("407", name, len(values))
    print("Forecast misses", [name for name, ok in tests.items() if not ok])
