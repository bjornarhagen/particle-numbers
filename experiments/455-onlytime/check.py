"""Maximize the lower envelope of signed limits and check finite counts directly."""

import argparse
import csv
from itertools import combinations
from pathlib import Path


S = 1 << 178
HERE = Path(__file__).resolve().parent


def rat(n, d=1):
    assert d > 0
    return S*n//d, -(-S*n//d)


def add(*terms):
    return sum(a for a, _ in terms), sum(b for _, b in terms)


def neg(x):
    return -x[1], -x[0]


def mul(x, y, *more):
    v = [a*b for a in x for b in y]
    z = min(v)//S, -(-max(v)//S)
    return mul(z, *more) if more else z


def square(x):
    return mul(x, x)


def div(x, y):
    if y[1] < 0:
        return div(neg(x), neg(y))
    assert y[0] > 0
    return mul(x, (S*S//y[1], -(-S*S//y[0])))


def greatest(rows):
    return max(a for a, _ in rows), max(b for _, b in rows)


def least(rows):
    return neg(greatest([neg(x) for x in rows]))


def magnitude(x):
    return max(abs(x[0]), abs(x[1]))


def nine(x):
    first, last = [u*10**9//S for u in x]
    assert first == last
    return first


def positive(x):
    assert x[0] > 0 or x[1] < 0
    return int(x[0] > 0)


def angle(q):
    series = rat(0)
    for j in range(100):
        term = rat((-1)**j, (2*j+1)*q**(2*j+1))
        prev, series = series, add(series, term)
    return series[0], prev[1]


def settings():
    a, b = 2*S, 3*S
    while b-a > 1:
        mid = (a+b)//2
        if mid*mid < 5*S*S:
            a = mid
        else:
            b = mid
    pi = mul(rat(4), add(angle(2), angle(3)))
    assert a*a < 5*S*S < b*b
    f = div(mul(rat(2), pi), mul(rat(5), (a, b)))
    assert 4*f[1] < 3*S
    assert 85*pi[0] > 64*(3*S+3*S//4)
    near = div(rat(2), add(rat(3), (a, b)))
    far = div(rat(2), add(rat(1), (a, b)))
    return pi, f, (near, far)


def exp_half(t):
    # The positive series from term 80 on is bounded by twice that term.
    assert 0 < t[0] <= t[1] < 5*S
    term = total = rat(1)
    for j in range(1, 81):
        term = mul(term, t, rat(1, 2*j))
        total = add(total, term)
    return div(rat(1), (total[0], total[1]+term[1]))


def line(offset, g, label):
    # Signed affine limit as a function of inward speed v.
    base = add(g, neg(square(offset)), mul(rat(-1, 2), offset))
    return mul(rat(2*label), offset), mul(rat(label), base)


def evaluate(piece, speed):
    slope, intercept = piece
    return add(mul(slope, speed), intercept)


def fit(pieces):
    left, right, candidates = [], [], []
    for slope, intercept in pieces:
        root = div(neg(intercept), slope)
        (left if positive(slope) else right).append(root)
    slow, fast = greatest(left), least(right)
    assert slow[1] < fast[0]
    # Each same-label pair exchanges its two branches at c=0.
    # Both give that same candidate speed, so count it only once.
    for i, j in combinations(range(4), 2):
        a, b = pieces[i]
        c, d = pieces[j]
        v = div(add(d, neg(b)), add(a, neg(c)))
        if (i, j) == (2, 3):
            first = candidates[0][1]
            assert max(v[0], first[0]) <= min(v[1], first[1])
            continue
        candidates.append((least([evaluate(p, v) for p in pieces]), v))
    candidates.sort(reverse=True)
    assert candidates[0][0][0] > candidates[1][0][1]
    best, v = candidates[0]
    assert slow[1] < v[0] and v[1] < fast[0] and best[0] > 0
    return slow, fast, v, best


def finite(n, theta, pi, c, P, gain):
    # Remove the closest whole half swing, using n directly.
    phase = mul(rat(n), theta)
    first, last = [(u+S//2)//S for u in phase]
    assert first == last
    z = mul(pi, add(phase, rat(-first)))
    k = rat(2*n, 5)
    assert k[0] >= 100*S and magnitude(z) < S
    drift = add(c, neg(mul(k, z)))
    error = add(div(rat(64), k), mul(square(z), k, (0, magnitude(z)), rat(1, 6)),
                mul((0, magnitude(c)), square(z), rat(1, 2)))[1]
    velocity = add(drift, (-error, error))
    B = add(P, div((-30*S, 30*S), k))
    ratio = add(rat(1), div((0, 2*S), square(k)))
    return mul(gain, add(B, neg(square(velocity))), ratio)


def table(name, header):
    with (HERE/name).open(newline="", encoding="ascii") as handle:
        rows = csv.reader(handle)
        assert next(rows) == header.split()
        return iter([tuple(map(int, row)) for row in rows])


def audit(details):
    tests = table("tests.csv", "clock t d G f slow fast best margin old")
    controls = table("controls.csv", "clock j margin passes f40 f41 d40 d41")
    a, b = 0, 1
    for _ in range(40):
        a, b = b, a+b
    assert 17*57+2*16 < 64*16
    assert 1001**3*57+2*1000**3 < 60*1000**3
    assert 15*32000+25*17*1001 < 57*16000
    pi, f, clocks = settings()
    misses = []
    records = []
    largest = 0
    for clock, theta in enumerate(clocks):
        t = mul(rat(5, 2), theta, pi)
        E = exp_half(t)
        travel = add(rat(1), neg(E))
        G = mul(rat(5, 16), travel)
        d = add(mul(rat(17, 32), t), mul(rat(-3, 4), travel))
        gain = mul(rat(25, 4), E)
        assert d[0] > f[1] and d[1] < 4*f[0]
        assert positive(add(mul(rat(2), add(square(d), G)), mul(rat(-17), square(f)))) == clock
        parts = []
        for m in (1, 2):
            for parity in range(2):
                offset = add(d, mul(rat(-m*m*(-1)**(parity+clock)), f))
                parts.append(line(offset, G, 1 if m == 1 else -1))
        slow, fast, v, best = fit(parts)
        for endpoint, sign in [(slow, 1), (fast, -1)]:
            shift = mul(rat(sign), add(d, rat(1, 4), neg(endpoint)))
            assert shift[0] > 0 and 2*shift[1] < 3*f[0]
        peak = mul(gain, best)
        at_old = [evaluate(p, rat(5, 4)) for p in parts]
        old = mul(gain, least(at_old))
        if clock:
            assert least(at_old[:2])[1] < 0
        row = (clock, *map(nine, (t, d, G, f, slow, fast, v, peak, old)))
        assert next(tests) == row
        records.append((slow, fast, peak, old))
        if not ((163+50*clock)*S < 100*v[0] and 100*v[1] < (166+50*clock)*S):
            misses.append((clock, "best speed"))
        scores = []
        for j in range(25):
            speed = rat(j, 8)
            initial = add(rat(1, 4), neg(speed))
            c, P = add(d, initial), add(square(initial), G)
            assert magnitude(c) < 4*f[0] and magnitude(initial) <= 3*S
            limits = [mul(gain, evaluate(part, speed)) for part in parts]
            score = least(limits)
            scores.append(score)
            passed = positive(score)
            calls = []
            for idx, n in enumerate((a, b, 2*a, 2*b)):
                gap = finite(n, theta, pi, c, P, gain)
                calls.append(positive(gap))
                signed = gap if idx < 2 else neg(gap)
                difference = magnitude(add(signed, neg(limits[idx])))
                largest = max(largest, difference)
                if difference*100000 >= 3*S:
                    misses.append((clock, j, n, "finite error"))
            row = (clock, j, nine(score), passed, *calls)
            assert next(controls) == row
            if details:
                print("455 checked", *row)
            if passed != (8+4*clock <= j <= 14+4*clock):
                misses.append((clock, j, "speed band"))
            if passed != (calls == [1, 1, 0, 0]):
                misses.append((clock, j, "finite signs"))
        i = max(range(len(scores)), key=scores.__getitem__)
        assert all(q[1] < scores[i][0] for j, q in enumerate(scores) if i != j)
        if i != 13+4*clock:
            misses.append((clock, i, "grid"))
    assert next(tests, None) is None and next(controls, None) is None
    left, right = records
    assert max(left[0][1], right[0][1]) < min(left[1][0], right[1][0])
    if not 2*left[2][0] > 5*right[2][1] or left[2][1] >= 3*right[2][0]:
        misses.append("clock gains")
    if 10*left[2][0] <= 13*left[3][1]:
        misses.append("speed gain")
    print("455 checked two intervals, two optima, 50 speeds and 200 finite signs.")
    print("455 largest certified deviation, upper in 1e-9", -(-largest*10**9//S))
    print("455 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
