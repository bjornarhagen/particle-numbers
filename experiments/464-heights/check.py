"""Independent polynomial signs and Fibonacci errors for 464."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALE = 2**202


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


def divide(x, y):
    assert y[0] > 0
    return times(x, (SCALE*SCALE//y[1], -(-SCALE*SCALE//y[0])))


def square(x):
    return times(x, x)


def root():
    a, b = 2*SCALE, 3*SCALE
    while b-a > 1:
        m = (a+b)//2
        if m*m < 5*SCALE*SCALE:
            a = m
        else:
            b = m
    return a, b


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def attenuation(t):
    term = total = frac(1)
    assert 0 < t[0] <= t[1] < 3*SCALE
    for j in range(1, 76):
        term = times(term, t, frac(1, 2*j))
        total = plus(total, term)
    return divide(frac(1), (total[0], total[1]+term[1]))


def scaled(x):
    a, b = [u*10**9//SCALE for u in x]
    assert a == b
    return a


def decision(x, cost):
    if x[0] > cost[1]:
        return 1
    if x[1] < -cost[1]:
        return -1
    assert x[0] >= -cost[0] and x[1] <= cost[0]
    return 0


def constants():
    cmax, w = Q(1, 64), Q(1, 400000)
    assert cmax**2*(3+cmax*w) < Q(6, 8000)
    assert Q(1244+56, 1000)+cmax**2 < Q(131, 100)
    assert 2*131 < 300 and 1+Q(4000, 128) < 40
    assert w*(Q(1, 8000**2)+Q(262, 100)*cmax**2)+cmax/128 < Q(1, 1000)
    assert 3*w+Q(1, 200) < 2 and Q(6, 1000) < 1
    # The largest reciprocal ratio is at k=400000, K=480000.
    cost = Q(480000**3+400000**3, 480000*400000*(480000**2-400000**2))
    assert 81001*cost < Q(1242, 1000)-Q(1, 6)
    assert Q(25, 12) > 2
    assert 566+1000*cmax < 582 and 2200-1000*cmax > 2180
    assert 582*w < Q(1, 10)
    t = Q(7501, 10000)
    assert 120*t-20*t**3+t**5 < Q(683*120, 1000)
    assert t*t < Q(632, 1000)
    t = Q(19, 25)
    assert t*(6-t*t) > Q(684*6, 1000)
    assert t*t < 6*(1-Q(100, 111))
    assert (1+2*w)*1000**2 < (1-2*w)*1001**2
    assert 683*1001+1350000*w < 684000
    assert 111*1001*582 < 650*100*1000 and 2*650 < 2180
    assert 1500-500 > Q(4398-500, 4)
    assert (1-2*w)*Q(27, 20)**2 > Q(311, 250)+Q(1, 6)+162002*w
    assert 111*(1001*610+1350000) < 2180000*100
    assert 610-582 == 2*14 and 4*560**2 > 1244000
    assert 17*w+Q(23, 1280) < 1 and 4*566 < 2300


def setup():
    pi = times(frac(4), plus(arc(2), arc(3)))
    rt = root()
    beta = times(frac(1, 2), plus(rt, frac(-1)))
    T = times(frac(5, 2), pi, square(beta))
    A = attenuation(T)
    B = plus(frac(21, 16), times(frac(-5, 16), A))
    c = plus(frac(-7, 4), times(frac(17, 32), T), times(frac(3, 4), A))
    f = divide(times(frac(2, 5), pi), rt)
    assert 222*SCALE < 1000*A[0] <= 1000*A[1] < 224*SCALE
    assert 1242*SCALE < 1000*B[0] <= 1000*B[1] < 1244*SCALE
    assert 0 < c[0] <= c[1] < SCALE//64
    assert 560*SCALE < 1000*f[0] <= 1000*f[1] < 566*SCALE
    return beta, B, c, f


def fib(n):
    if n <= 2:
        return int(n != 0)
    a, b = fib(n//2), fib(n//2+1)
    return a*a+b*b if n % 2 else a*(2*b-a)


def signed_height(B, n, d):
    # G has sign of this cubic. Keep the full interval until final scaling.
    m = n+d
    return plus(times(B, frac(n*m*d*(n+m))), frac(-405005*(n**3+m**3), 2))


def pure(j, n, m, beta, B, c, f):
    v = frac(1)
    for _ in range(j):
        v = times(v, minus(square(beta)))
    # Fibonacci identity gives p=(-1)^j f (1-v), q=4 f (1-v^2).
    p = times(frac(1 if j % 2 == 0 else -1), f, plus(frac(1), minus(v)))
    q = times(frac(4), f, plus(frac(1), minus(square(v))))
    assert max(map(abs, p))*1000 < 566*SCALE and max(map(abs, q))*1000 < 2264*SCALE
    ratio = frac(n*n, m*m)
    diff = plus(times(B, plus(frac(1), minus(ratio))),
                times(ratio, square(plus(q, minus(c)))),
                minus(square(plus(p, minus(c)))))
    mid = plus(B, minus(square(f)), minus(square(c)))
    cost = frac(405005*(m**3+n**3), 2*n*m**3)
    sign = decision(plus(diff, minus(mid)), cost)
    return (j, n, m, scaled(diff), scaled(plus(diff, minus(cost))),
            -scaled(minus(plus(diff, cost))), sign)


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    constants()
    tests = table("tests.csv", "j l n m first gap", 120)
    controls = table("controls.csv", "j n m center low high call", 20)
    beta, B, c, f = setup()
    limit = plus(B, minus(square(plus(f, c))))
    misses = []
    for j in range(32, 52):
        n = fib(j)
        for ell in range(25, 31):
            d = fib(ell)
            m = n+d
            assert 10**6 <= n < m < fib(j+1) < 2*n
            value = times(frac(25, 4*d*m**3), signed_height(B, n, d))
            saved = next(tests)
            first = saved[4]
            assert 1 <= first <= n
            assert signed_height(B, n, first-1)[1] <= 0 < signed_height(B, n, first)[0]
            assert saved == (j, ell, n, m, first, scaled(value))
            if not 162000 < first < 165000:
                misses.append(("offset", j, ell))
            if ell <= 26:
                ok = value[1] < 0
            elif ell == 27:
                ok = value[0] > 0 and value[1] < 3*SCALE
            else:
                ok = value[0] > 5*SCALE and value[1] < 13*SCALE
            if not ok:
                misses.append(("gap", j, ell))
            if details and (j in (32, 51) or ell == 30):
                print("464 bound", *saved)
        m = 2*fib(2*j)
        assert fib(2*j+1) < m < fib(2*j+2)
        row = pure(j, n, m, beta, B, c, f)
        assert row == next(controls)
        if row[-1] != (0 if j < 37 else (1 if j % 2 == 0 else -1)):
            misses.append(("call", j))
        if details:
            print("464 pure", *row)
    print("464 verified scalar guards, 120 bounds and 20 pure rows.")
    print("464 sharp limit in billionths", scaled(limit), "forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
