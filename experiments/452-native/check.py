"""Verify the single-frame test with a first-order lift to (a, a′/w, a²)."""

import argparse
import csv
from fractions import Fraction as Q
from operator import mul
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 2**144
ORDER = 39
COUNTS = tuple(range(1, 100))+(100, 144, 233, 377, 466, 610, 754, 987)


def bound_angle(base):
    total = Q(0)
    for j in range(80):
        term = Q(1, (2*j+1)*(-base*base)**j*base)
        total += term
    return total, total-term


def reciprocal(x):
    """Enclose 1/exp(x). The tail starting with term 48 is <2 times that term."""
    assert 0 < x < 2
    term = value = Q(1)
    for i in range(1, 49):
        term *= x/i
        value += term
    return 1/(value+term), 1/value


def times():
    p, q = bound_angle(2)
    r, s = bound_angle(3)
    lo, hi = 4*(p+r), 4*(q+s)
    assert Q(314159, 100000) < lo < hi < Q(3927, 1250)
    a, b = Q(2), Q(3)
    for _ in range(132):
        mid = (a+b)/2
        if mid*mid < 5:
            a = mid
        else:
            b = mid
    assert a*a < 5 < b*b and Q(2236, 1000) < a < b < Q(2237, 1000)
    gold = ((3-b)/2, (3-a)/2)
    lower, upper = 5*lo*gold[0]/2, 5*hi*gold[1]/2
    grid = 2**116
    t = Q(int(upper*grid)+1, grid)
    delta = Q(2, grid)
    assert Q(2999, 1000) < t-delta < lower < upper < t < 3
    assert delta < Q(1, 2**100)
    bottom = reciprocal(t/2)[0]
    top = reciprocal((t-delta)/2)[1]
    assert top-bottom < Q(1, 2**96)
    assert Q(222, 1000) < reciprocal(Q(3001, 2000))[0]
    assert reciprocal(Q(2999, 2000))[1] < Q(224, 1000)
    assert reciprocal(Q(1, 2))[1] < Q(2, 3)
    return t, delta, bottom, top, gold


def membership(gold):
    values = []
    for n in range(1, max(COUNTS)+1):
        a, b = [int(n*theta+Q(1, 2)) for theta in gold]
        assert a == b
        gap = abs(n*n - 3*n*a + a*a)
        assert gap == 1 or gap >= 4
        if gap == 1:
            values.append(n)
    assert values[:2] == [1, 2]
    assert all(x+y == z for x, y, z in zip(values, values[1:], values[2:]))
    assert sum(values[-2:]) > max(COUNTS)
    return set(values)


def advance(position, speed, h, d, w5, n):
    """All residuals returned with denominator 10 w5 d S³ for w=w5/5."""
    p = [position]
    q = [speed]
    z = [position*position//S]
    d1, h1 = 5*d, h*w5
    d2 = 10*w5*d*S
    linear = (8*n*n-50)*S
    drag = 5*w5*S
    r1 = r2 = 0
    for j in range(1, ORDER+1):
        # Use the first j coefficients for all three right sides.
        pp = sum(map(mul, p, reversed(q)))
        pz = sum(map(mul, p, reversed(z)))
        u, err1 = divmod(h1*q[-1], j*d1)
        v, err2 = divmod(-h*(linear*p[-1]+drag*q[-1]+50*pz), j*d2)
        z.append((2*h1*pp)//(j*d1*S))
        p.append(u)
        q.append(v)
        r1 += err1
        r2 += err2
    # Complete the first two residuals. Check z separately against
    # the full square in the original cubic, including the high powers.
    r1 += abs(h1*q[-1])
    defect = 0
    for j in range(ORDER+1):
        row = p[:j+1]
        defect += abs(S*z[j]-sum(map(mul, row, reversed(row))))
    for offset in range(ORDER+1):
        row = p[offset:]
        pz = sum(map(mul, row, reversed(z)))
        tail = 50*pz
        if offset == 0:
            tail += linear*p[-1]+drag*q[-1]
        else:
            defect += abs(sum(map(mul, row, reversed(row))))
        r2 += h*abs(tail)
    cost = 2*w5*S*S*r1 + S*r2 + 50*h*sum(map(abs, p))*defect
    return sum(p), sum(q), cost


def replay(n, moving, target, dt, bottom, top):
    w5 = max(2*n, 5)
    count = max(80, (8*w5+4)//5)
    h, d = (target/count).as_integer_ratio()
    start = Q(-25 if moving else 0, 4*w5)
    v = int(start*S)
    initial = abs(start-Q(v, S))
    a = S
    error = 0
    for _ in range(count):
        a, v, loss = advance(a, v, h, d, w5, n)
        error += loss
    radius = 2**27*(initial+Q(error, 10*w5*d*S**3))
    assert radius < Q(1, 2**48), (n, moving, count, float(radius))
    tolerance = radius + dt*Q(2*n+10, 5)
    amplitude = Q(abs(a), S)
    low = max(0, amplitude-tolerance)**2 - top
    high = (amplitude+tolerance)**2 - bottom
    assert low*high > 0, (n, moving, "zero")
    tick = (high*2**30)//1
    assert tick <= low*2**30 <= high*2**30 < tick+1
    return tick, int(high > 0), min(abs(low), abs(high))


def read(filename, names):
    with (ROOT/filename).open(newline="", encoding="ascii") as file:
        rows = csv.reader(file)
        assert next(rows) == names.split()
        data = [tuple(map(int, row)) for row in rows]
    assert [r[0] for r in data] == list(COUNTS)
    assert len(data) == 107
    return data


def audit(details):
    tests = read("tests.csv", "n fib gap30 bright")
    controls = read("controls.csv", "n rest30 rest three30 three")
    t, delta, base_lo, base_hi, angle = times()
    truths = membership(angle)
    wrong = [[], [], []]
    forecasts = []
    for test, control in zip(tests, controls):
        n = test[0]
        label = int(n in truths)
        x, bright, guard = replay(n, True, t, delta, base_lo, base_hi)
        y, still, _ = replay(n, False, t, delta, base_lo, base_hi)
        z, late, _ = replay(n, True, Q(3), 0, base_lo, base_hi)
        assert test == (n, label, x, bright), n
        assert control == (n, y, still, z, late), n
        for errors, value in zip(wrong, (bright, still, late)):
            if value != label:
                errors.append(n)
        if n >= 100 and (bright != label or 8*n*n*guard <= 1):
            forecasts.append((n, "tail or margin"))
        if n >= 400 and still:
            forecasts.append((n, "at rest"))
        if n in (233, 377, 466, 610) and late != (n in (233, 466)):
            forecasts.append((n, "rounded time"))
        if details and (n % 20 == 0 or n > 100 or n in truths):
            print("452 lifted", n, label, x, y, z, flush=True)
    errors = sum(1 for i in wrong[0] if i < 100)
    if errors:
        forecasts.append("all 99")
    if errors > 4:
        forecasts.append("95 of 99")
    if sum(1 for i in wrong[1] if i < 100 and i in truths) < 3:
        forecasts.append("at least three misses at rest")
    print("452 checked 321 integrations and sign and rounding margins.")
    print("Wrong calls, push then rest then rounded", wrong)
    print("Forecast misses", forecasts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
