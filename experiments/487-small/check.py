"""Independent small-wave audit via a first-order system and certified stationary points."""

import argparse
import csv
from fractions import Fraction as Q
from operator import mul
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**236
S = 2**167
ORDER = 40
COUNTS = (5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 20, 21, 30, 34, 37, 38, 40, 50, 55, 64, 89, 100)


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def square(x):
    return times(x, x)


def arc(q):
    y = frac(0)
    for j in range(156):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def divide(a, b):
    assert b[0] > 0
    return times(a, (SCALE**2//b[1], -(-SCALE**2//b[0])))


def exponential(y):
    assert 0 <= y[0] <= y[1] <= 14*SCALE
    val = term = frac(1)
    for j in range(1, 146 if y[1] > 4*SCALE else 92):
        term = times(term, y, frac(1, j))
        val = plus(val, term)
    # Tail bounded by another copy of the last term.
    return val[0], val[1]+term[1]


def decay(y):
    return divide(frac(1), exponential(y))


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
    return p, q, cost


def polynomial(coeffs, x):
    value = 0
    for c in reversed(coeffs):
        value = c+(value*x)//S
    return value


def stationary(p, q, index, d, radius):
    # Newton is used only to propose an interval. The checked endpoints
    # and angular increment bound establish that it contains the peak.
    deriv = [i*v for i, v in enumerate(q) if i]
    root = S//2
    for _ in range(9):
        step = polynomial(q, root)*S//polynomial(deriv, root)
        root = min(S, max(0, root-step))
    guard = radius+ORDER+1
    for bits in range(46, -1, -1):
        low = max(0, root-(S >> bits))
        high = min(S, root+(S >> bits))
        left = polynomial(q, low)
        right = polynomial(q, high)
        if left*right < 0 and min(abs(left), abs(right)) > guard:
            break
    else:
        raise AssertionError("No bracket")
    time_lo = frac(index*S+low, d*S)[0]
    time_hi = frac(index*S+high, d*S)[1]
    error = guard+((high-low)**2+25*S-1)//(25*S)
    pos = abs(polynomial(p, low))
    assert pos > error
    amplitude = frac(pos-error, S)[0], frac(pos+error, S)[1]
    return (time_lo, time_hi), square(amplitude)


def integrate(n):
    # w5 = 5k = 2n. Step fraction converts to physical time by 1/d.
    d = w5 = 2*n
    initial = -25*S//(4*w5)
    pos, velocity = S, initial
    sum_cost = 0
    radius_den = 10*w5*d*S**2
    results = []
    for index in range(12*d):
        p, q, loss = advance(pos, velocity, 1, d, w5, n)
        pos, velocity = sum(p), sum(q)
        sum_cost += loss
        radius = (1+(sum_cost+radius_den-1)//radius_den)*2**20
        assert radius*2**42 < S, (n, index, "residual")
        assert min(abs(q[0]), abs(velocity)) > radius+ORDER+1
        if q[0]*velocity < 0:
            peak = stationary(p, q, index, d, radius)
            if results:
                assert results[-1][0][1] < peak[0][0]
                assert results[-1][1][0] > peak[1][1]
            results.append(peak)
            if len(results) == n+1:
                return results
    raise AssertionError("Not enough peaks")


def proof(T, F):
    assert 3*130**2*64 > (64+17)*40000
    assert 3*131**2-100**2 < 42000
    assert Q(13, 10)*(1+Q(1, 4)+Q(1, 4)) < 2
    assert exponential(frac(63, 5))[1] < SCALE*2**20
    assert (1+Q(1, 4)+Q(1, 8))/5 < 3
    W = Q(400, 64*9**2-425)
    assert 9*W < Q(76, 100) and W < Q(85, 1000)
    assert 1+W/4 < Q(17, 16)
    assert Q(3, 2)-(1+3*W/2)**2/2 > Q(1, 16)
    lo, hi = Q(T[0], SCALE), Q(T[1], SCALE)
    assert lo > Q(7853, 1000) and hi < Q(7855, 1000)
    assert 17*W*9 < 16 and Q(3, 2)*9*W < lo/4
    assert lo/2 > Q(13, 4)+3*W
    assert hi*10*(1+Q(17*85, 32000))/9 < Q(915, 100)
    assert decay(frac(915, 200))[0]*100 > SCALE
    W = Q(400, 64*34**2-425)
    assert 34*W < Q(185, 1000) and W < Q(55, 10000)
    assert 30 < 34 and 4+2 < 10 < 17-1
    assert hi*35*(1+Q(17*55, 320000))/34 < Q(812, 100)
    assert decay(frac(812, 200))[0]*1000 > 17*SCALE
    assert Q(5, 4)-W*65/192 > Q(124, 100)
    assert 17*hi/32 < 3+Q(124, 100)
    assert lo/2-Q(13, 4)-3*W > Q(65, 100)
    assert Q(1175, 1000)*34*W < lo/2
    a, b = lo/4, hi/4
    left = a-b*b/68-Q(3, 2)*34*W
    right = a-Q(1175, 1000)*34*W-2*b*b/34+a/35
    assert min(left, right)*F[0]*100 > 3*SCALE


def is_positive(x):
    assert x[0]*x[1] > 0
    return x[0] > 0


def down(x, digits=10):
    a, b = [u*10**digits//SCALE for u in x]
    assert a == b, (digits, x)
    return a


def between(x, a, b, den):
    return a*SCALE < x[0]*den <= x[1]*den < b*SCALE


def study(n, pi, F, thresholds):
    data = integrate(n)
    first = data[0][1]
    # R A/(1-H) - R [A/2 + 25/(16A)], A=pi/2.
    main = divide(times(pi, frac(5, 4)), plus(frac(1), minus(first)))
    correction = plus(times(pi, frac(5, 8)), divide(frac(125, 16), pi))
    estimate = plus(main, minus(correction))
    early = down(plus(estimate, frac(1, 2)), 0) if is_positive(plus(first, frac(-3, 4))) else 0
    shift = down(plus(estimate, frac(-n)), 9)
    details = []
    crossings = []
    for j, (time, peak) in enumerate(data, 1):
        target = thresholds[j-1]
        gap = plus(peak, minus(target))
        flat = plus(peak, minus(F))
        crossings.append((is_positive(plus(peak, frac(-1, 100))), is_positive(gap), is_positive(flat)))
        if n in [34, 37, 38, 55] or n-j <= 1:
            details.append((n, j, down(time, 8), down(peak), down(target), down(gap), down(flat)))
        if j == n:
            margin = between(times(flat, frac(n*n)), 0, 4, 100)
            margin &= between(times(gap, frac(n)), 35, 41, 1000)
    answers = []
    for column in (1, 2):
        end = next((j for j, v in enumerate(crossings) if not v[0] or not v[column]), None)
        answers.append(-1 if end is None else end if crossings[end][0] else 0)
    row = (n, down(first), shift, early, *answers)
    misses = []
    if (n <= 10) != (early == 0) or (n in (11, 12, 13) and early <= n) or (n >= 20 and early != n):
        misses.append(("early", n))
    if answers[0] != (n if n >= 7 else 0):
        misses.append(("lap", n))
    if n >= 34 and answers[1] != n:
        misses.append(("bare", n))
    if crossings[-1][1] or (n >= 34 and not margin):
        misses.append(("peak", n))
    return row, details, misses


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n first shift early lap bare", 23)
    controls = table("controls.csv", "n j time peak threshold gap flat", 225)
    pi = times(frac(4), plus(arc(2), arc(3)))
    T = times(frac(5, 2), pi)
    F = decay(times(frac(1, 2), T))
    proof(T, F)
    thresholds = [times(F, decay(times(T, frac(1, 4*j)))) for j in range(1, 102)]
    failures = []
    for n in COUNTS:
        row, lines, misses = study(n, pi, F, thresholds)
        assert row == next(tests), ("test", n)
        for line in lines:
            assert line == next(controls), ("peak", n, line[1])
        failures.extend(misses)
        if details:
            print("487 count", *row)
            print("487 nth return", *lines[-2])
    assert next(tests, None) is None and next(controls, None) is None
    print("487 verified residual bounds, 23 decisions and 225 peak rows. Forecast misses", failures)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
