"""391. Independently verify the two distances, contrast ranks and reading costs."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import ceil, factorial, floor
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RATIONAL = Q(137, 360)
SIZES = sorted([2**i for i in range(1, 13)]+[359, 360, 361, 720, 1080, 1440, 1800])


def pairs():
    angles = ((Q(0), Q(1)), (Q(4, 5), Q(3, 5)), (Q(1), Q(0)))
    for a in (Q(0), Q(1, 8), Q(1, 3), Q(1, 2), Q(1)):
        for (x, y), (u, v) in product(angles, repeat=2):
            for label in (-1, 1):
                mean = Q(0)
                for draw in (-1, 1):
                    response = a*x*u+draw*y*v
                    assert -1 <= response <= 1
                    mean += (1+label*a*draw)*response/2
                assert mean == a*(x*u+label*y*v)
        for n in range(4):
            left = right = best = Q(0)
            for answers in product((-1, 1), repeat=n):
                plus = minus = Q(1)
                for s in answers:
                    plus *= (1+s*a)/2
                    minus *= (1-s*a)/2
                vote = sum(answers)
                left += plus*(1 if vote < 0 else Q(1, 2) if vote == 0 else 0)
                right += minus*(1 if vote > 0 else Q(1, 2) if vote == 0 else 0)
                best += min(plus, minus)/2
            assert left == right == best


class Uncertain(Exception):
    pass


def certain(test):
    if not test:
        raise Uncertain


def constants():
    low, high = 2*BASE, 3*BASE
    while high-low > 1:
        mid = (low+high)//2
        if mid*mid < 5*BASE**2:
            low = mid
        else:
            high = mid
    golden = Q(3*BASE-high, 2*BASE), Q(3*BASE-low, 2*BASE)

    def atan(q):
        # Group a positive and negative term, keeping the next positive as a bound.
        n = 0
        total = 0
        p = q
        while p < BASE:
            j = 4*n+1
            total += BASE*((j+2)*q*q-j)//(p*j*(j+2)*q*q)
            p *= q**4
            n += 1
        return total, total+n+1

    a, b = atan(2)
    c, d = atan(3)
    return golden, (Q(4*(a+c), BASE), Q(4*(b+d), BASE))


@cache
def reduced(y):
    assert 1 <= y <= 2
    a = y.numerator-y.denominator
    b = y.numerator
    lo = hi = BASE
    l = h = 0
    for k in range(1, PREC+1):
        lo = lo*a//b
        hi = -(-hi*a//b)
        l += lo//k
        h -= -hi//k
    h -= (-hi*a)//((k+1)*(b-a))
    return Q(l, BASE), Q(h, BASE)


@cache
def log_price(k):
    val = Q(100*k)
    power = 0
    while val > 2:
        val /= 2
        power += 1
    return tuple(x+power*y for x, y in zip(reduced(val), reduced(Q(2))))


def cosine(u, v):
    # Horner evaluation on one quadrant, bounding the first omitted term.
    x, y = floor(u*BASE), ceil(v*BASE)
    j = 2*(PREC//5)
    assert 0 <= x <= y <= 2*BASE and BASE * 2**(j+2) <= factorial(j+2)
    low = high = BASE
    for d in range(j, 0, -2):
        assert low >= 0
        denom = d*(d-1)*BASE**2
        low, high = BASE+(-y*y*high)//denom, BASE-(x*x*low)//denom
    return Q(low-1, BASE), Q(high+1, BASE)


@cache
def angle(w, j):
    x, y = [v*j for v in w]
    p = round(x)
    certain(round(y) == p and not x < p < y)
    lo, hi = sorted((abs(x-p), abs(y-p)))
    if not hi:
        return (lo, hi), (Q(0), Q(0))
    low, high = cosine(PI[0]*(Q(1, 2)-hi), PI[1]*(Q(1, 2)-lo))
    result = low/(PI[1]*y), high/(PI[0]*x)
    certain(0 < result[0] <= result[1] <= 1)
    return (lo, hi), result


@cache
def terms(w, h, j):
    lo, hi = angle(w, j)[1]
    return (lo, hi) if h == 1 else (lo*lo, hi*hi)


@cache
def ratio(w, h, k, j):
    a, b = log_price(k)
    x, y = terms(w, h, j)
    return a/(y*y), b/(x*x)


def tight_upper(z, interval, scale=1):
    a, b = interval
    certain(z-1 < a*scale and b*scale <= z)


def weak(w, h, limit, fields):
    first, k, winner, ceiling = map(int, fields)
    assert all(1 <= j <= limit for j in (first, k, winner))
    order = sorted(range(1, limit+1), key=lambda j: terms(w, h, j)[1])
    blind = [j for j in order if not terms(w, h, j)[1]]
    assert blind == ([j for j in range(360, limit+1, 360)] if w[0] == RATIONAL else [])
    for x, y in zip(order, order[1:]):
        certain(terms(w, h, x)[1] < terms(w, h, y)[0] or not terms(w, h, y)[1])
    assert first == order[0] and winner == order[k-1]
    if blind:
        assert k == 1 and first == min(blind) and ceiling == -1
        return order, None
    price = ratio(w, h, k, winner)
    for i, j in enumerate(order, 1):
        if i != k:
            certain(ratio(w, h, i, j)[1] < price[0])
    tight_upper(ceiling, price)
    if w == G and limit >= 8:
        assert k == 1 and winner == max(x for x in FIB if x <= limit)
    return order, price


def positions(w, order):
    if w == G:
        # Check both minima against every index, treating the same rational
        # represented with larger denominator as a tie for eta.
        m = max(x for x in FIB if x <= len(order))
        a, b = angle(w, m)[0]
        u = Q(round(m*w[0]), m)
        for j in order:
            if j == m:
                continue
            x, y = angle(w, j)[0]
            certain(b < x)
            if Q(round(j*w[0]), j) == u:
                assert m < j
            else:
                certain(b*j < x*m)
        return m, m, Q(len(order), m)
    assert w[0] == w[1]
    distance = {j: min((w[0]*j) % 1, (-w[0]*j) % 1) for j in order}
    i = min(order, key=lambda j: (distance[j], j))
    k = min(order, key=lambda j: (distance[j]/j, j))
    r = len(order)*distance[k]/k/distance[i] if distance[i] else Q(0)
    return i, k, r


def check_extra(row, w, h, order, price):
    menu, limit, zeros = map(int, row[:3])
    assert zeros == sum(terms(w, h, j)[1] == 0 for j in order)
    i, k, r = positions(w, order)
    assert row[3:6] == [str(i), str(k), str(r)]
    s, t, low, high = map(int, row[10:])
    a, b = terms(w, h, order[0])
    certain(s <= (1+a)*5*10**14 <= (1+b)*5*10**14 < s+1)
    certain(t-1 < (1+a)*5*10**14 <= (1+b)*5*10**14 <= t)
    if price is None:
        assert r == 0 and low == high == -1 and s == t
        return
    certain(0 < a <= b <= Q(1, 2))
    assert 0 < low <= high and 1 <= r <= limit
    tight_upper(low, price, Q(1, 16))
    tight_upper(high, price, 32)
    delta = angle(w, i)[0]
    eta = tuple(d/k for d in angle(w, k)[0])
    for rank, j in enumerate(order, 1):
        test = max(2*eta[1], rank*delta[1]/limit)/(PI[0]*w[0])
        certain(test**h <= terms(w, h, j)[0])
        if menu == 2:
            assert terms(w, h, j) == tuple(x**2 for x in terms(w, 1, j))
    j = order[ceil(r/4)-1]
    certain(terms(w, h, j)[1] <= (3*eta[0]/w[1])**h)


def read(name, fields, count):
    with (ROOT/name).open(newline="", encoding="ascii") as f:
        reader = csv.reader(f, strict=True)
        header = fields.split()
        assert next(reader) == header
        rows = list(reader)
    assert len(rows) == count
    for row in rows:
        assert len(row) == len(header)
        for v, key in zip(row, header):
            assert v == str(Q(v) if key == "R" else int(v))
    return rows


def monotone(old, fields, price):
    if old and price is not None:
        prior, bounds = old
        assert bounds is not None
        if prior[1:3] == fields[1:3]:
            assert bounds == price
        else:
            certain(bounds[1] < price[0])
    return fields, price


def verify(widths, rows, details):
    changes = []
    previous = {}
    for m, row in enumerate(widths, 2):
        assert int(row[0]) == m
        for w, fields in [(G, row[1:5]), ((RATIONAL, RATIONAL), row[5:9])]:
            _, cost = weak(w, 1, m, fields)
            previous[w] = monotone(previous.get(w), fields, cost)
        a = previous[G][1]
        b = previous[(RATIONAL, RATIONAL)][1]
        if b is None:
            assert m == 360 and row[-1] == "-1"
        else:
            certain(a[1] < b[0] or a[0] > b[1])
            assert row[-1] == ("1" if a[0] > b[1] else "-1")
            if m > 2 and row[-1] != widths[m-3][-1]:
                changes.append(m)
    challenges = {
        "start": widths[0][-1] == "1",
        "changes": len(changes) == 10,
        "locations": changes == [3, 5, 8, 13, 21, 34, 42, 55, 113, 144],
        "42": 42 in changes,
        "rank 42": widths[40][6] == "2",
        "early G": all(row[2] == "1" for row in widths if int(row[0]) < 8),
    }
    if details:
        print("391 changes before 360", changes, flush=True)
    previous = {}
    for (menu, m), row in zip(product(range(1, 6), SIZES), rows, strict=True):
        assert row[:2] == [str(menu), str(m)]
        if menu <= 2:
            w, h = G, menu
        else:
            value = (RATIONAL, RATIONAL+Q(1, 100000000), Q(4*m*m+1, 8*m*m))[menu-3]
            w, h = (value, value), 1
        fields = row[6:10]
        order, price = weak(w, h, m, fields)
        check_extra(row, w, h, order, price)
        if menu < 5:
            previous[menu] = monotone(previous.get(menu), fields, price)
        if menu in (1, 3) and m <= 360:
            expected = widths[m-2]
            assert fields == (expected[1:5] if menu == 1 else expected[5:9])
        if menu == 3 and m == 359:
            challenges["A before zero"] = row[3:5] == ["113", "247"]
        if menu == 4 and m >= 360:
            multiples = list(range(360, m+1, 360))
            challenges[menu, m] = tuple(map(int, fields[:3])) == (
                multiples[-1], len(multiples), multiples[0])
            if m == 4096:
                x, y = [(1+v)/2 for v in terms(w, h, order[0])]
                challenges["sign"] = Q(500000013, 10**9) < x <= y < Q(500000014, 10**9)
        if menu == 5:
            challenges[menu, m] = int(fields[1]) == len(range(2, m+1, 2))
            if m == 4096:
                a, b = ratio(w, h, 1, order[0])
                challenges["multiple"] = Q(66, 25) < price[0]/b <= price[1]/a < Q(133, 50)
        if details and m in (359, 360, 4096):
            print("391", " ".join(row), flush=True)
    print("391 checked 359 widths, 95 resonance rows and sign controls")
    print("Forecast misses", [key for key, passed in challenges.items() if not passed])


def main(details):
    global G, PI, PREC, BASE, FIB
    pairs()
    widths = read("widths.csv", "M G_m G_k G_count G_Q A_m A_k A_count A_Q sign", 359)
    rows = read("resonances.csv",
                "menu M zeros delta eta R m k count Q score_lo15 score_hi15 lower upper", 95)
    FIB = [1, 1]
    while FIB[-1] <= max(SIZES):
        FIB.append(sum(FIB[-2:]))
    for PREC in (208, 416, 832):
        BASE = 1 << PREC
        for f in (reduced, log_price, angle, terms, ratio):
            f.cache_clear()
        G, PI = constants()
        try:
            verify(widths, rows, details)
            return
        except Uncertain:
            if details:
                print("391 refining above", PREC, "bits", flush=True)
    raise ArithmeticError("Unresolved comparison")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
