"""375. Independently check the wave identities and both photon bounds."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent


def radial(m):
    b = 12
    for R, l, w, f, fs in product(range(-2, 3), repeat=5):
        t = 1-b*b*R*R
        P = 1+Q(l, 2)
        V = 1+2*l+Q(5*l*l, 4)
        assert V-P**2 == l+l*l
        second = 1+l+Q(3*l*l, 4)
        assert second == P**2+Q(l*l, 2) == V-P*l
        # Radial and height contributions after division by g.
        z2 = 1-b*b*l*l-w*w
        uu = second*w*w-P*l*(1-w*w)
        zz = second*z2-P*l*(1-z2)
        assert uu+zz == 1+Q(l*l, 4)-V*b*b*l*l
        lg = t*uu-(R+b*b*R**3)*P*w+zz
        # Terms for U^-1/2, c_m, and their pairwise products with g.
        shape = -R*R+Q(5*t*R*R, 4)
        cross = t*R*P*w-2*m*f*R*(P*w+Q(R, 2))
        core = Q(2*m*fs, b*b)
        left = lg+shape+cross+core
        a, x, y, z = b*l, b*w*R, b*R*R, Q(m*f, b)
        right = (1+Q(l*l, 4)-V*(a*a+x*x)+P*a*y-2*P*x*(y+z)
                 +Q(R*R-5*y*y, 4)-m*f*R*R+core)
        assert left == right
        assert ((y+z)**2+2*P*x*(y+z)+V*x*x
                == (P*x+y+z)**2+(V-P*P)*x*x)
        assert (Q(y*y, 2)+V*a*a-P*a*y-Q(l*l, 4)
                == (y-P*a)**2/2+(V-P**2/2-Q(1, 4*b*b))*a*a)


def margins():
    for n in (8, 10):
        m = (n-2)//2
        radial(m)
        assert Q(24*(n+1), 1024) < Q(1, 3)
        assert 3*2**(n+1) < 128**2
        assert (Q(128*3, 2048)+Q(1, 3))**2 < Q(1, 2)
        assert Q(1, 2)+Q(9, 8) < 2
        volume = Q(1)
        for i in range(1, n//2+1):
            volume *= Q(3, i)
        assert volume >= 1
        assert 4*16**(n+1)*2**n*2048**2 <= 2**78
        assert 2*(32+1+2) == 70
        assert n >= 8 and Q(11, 9)/(1-Q(21, 64)) < 2
        slope = Q(1, 20)
        assert 2*(1-slope) >= 1 and slope*(Q(1, 10)-slope) == Q(1, 400)
        assert 400*2*2**79 < 2**89-1
        assert 2+Q(9, 16)-1-Q(16, 64) > 0
        r = Q(1, 12)
        assert Q(1, 2)-r*r/4 > 0 and m*m-m > Q(1, 2)
        assert 4-1-2 > 0
        base = 2*r+Q(5, 4)*r*r
        assert base+r*r*(1+m+4*m*(1+m)) < 1
        assert base+r*r*(1+m*m)+2*r*(1+r/2) < 1
        assert 64-5-12 > 18 and 2*12**2 < 18**2 and 2*12**2 > 13**2
        assert 12**2+5**2 == 13**2 and 2**2 >= 4
        assert 2*(18-12) == 12 and 2*(23+12) == 70
        assert 12*2 < 8*2**58 and Q(1, 2*2*12) > Q(1, 64)
        assert 89+6 == 95 and 2*104-2*70 == 68


class Undecided(Exception):
    """Outward endpoints have not yet settled a test."""


def point(x):
    return x*S, x*S


def add(*values):
    return sum(x[0] for x in values), sum(x[1] for x in values)


def times(x, n, divisor=1):
    a, b = x if n >= 0 else x[::-1]
    return a*n//divisor, -((-b*n)//divisor)


def less(x, y):
    if x[1] < y[0]:
        return True
    if x[0] > y[1]:
        return False
    raise Undecided("inequality")


def save(x):
    a, b = (v*10**9//S for v in x)
    if a != b:
        raise Undecided("decimal")
    return a


def series(a, b):
    # For a/b in [1,2], expand in z=1-b/a.
    assert b <= a <= 2*b
    low = high = 0
    power_a = power_b = S
    z = a-b
    for k in range(1, PRECISION+1):
        power_a = power_a*z//a
        power_b = -((-power_b*z)//a)
        low += power_a//k
        high -= (-power_b)//k
    high -= (-2*power_b*z)//(a*(PRECISION+1))
    return low, high


def log(x):
    answer = []
    for i, u in enumerate(x):
        if u <= 0:
            raise Undecided("positive argument")
        b, count = S, 0
        while u < b:
            u *= 2
            count -= 1
        while u > 2*b:
            b *= 2
            count += 1
        answer.append(series(u, b)[i]+times(L2, count)[i])
    return tuple(answer)


def first_true(test):
    a, b = 0, 1
    assert not test(a)
    while not test(b):
        a, b = b, 2*b
    while b-a > 1:
        middle = (a+b)//2
        if test(middle):
            b = middle
        else:
            a = middle
    assert not test(b-1) and test(b)
    return b


def exponent(value):
    result = first_true(lambda k: less(value, times(L2, k)))
    assert less(times(L2, result-1), value) and less(value, times(L2, result))
    return result


def compute():
    reports, rows, budgets = {}, [], []
    inverses = (4, 100, 128, 1 << 64, 1 << 1024)
    increases, decreases = {}, {}
    for r in inverses:
        lr = log(point(r))
        increases[r] = add(log(point(400)), log(add(lr, times(L2, 2))))
        decreases[r] = add(log(add(lr, times(L2, -1))), times(L2, -1))
    assert less(times(L2, 98), point(68))
    observed = {"u": [], "v": []}
    old = {}
    x = 32
    for j in range(6, 25):
        x *= 2
        size = times(L2, j)
        lx, ly = log(point(x+33)), log(point(x-23))
        a = add(point(2*x+70), times(L2, 78), times(lx, 1, 2))
        b = add(point(2*x-70), times(log(point(12)), -1),
                times(log(point(3)), 1, 2), times(ly, 1, 2))
        assert less(L2, b) and less(b, a)
        assert x+33 < 4*x and 3*(x-23) > x
        u, v = times(add(lx, times(size, -1)), 1, 2), times(add(size, times(ly, -1)), 1, 2)
        reports["ordering", j] = less(v, u) == (j > 6)
        for name, val in (("u", u), ("v", v)):
            if name in old:
                reports["decrease", name, j] = less(val, old[name])
            old[name] = val
            if less(times(val, 100), point(1)):
                observed[name].append(j)

        def ratio(s):
            return add(point(2*s-140), times(L2, -95), times(size, -1, 2),
                       times(log(point(x+s)), 1, 2))

        s = first_true(lambda k: less(L2, ratio(k)))
        reports["doubling", j] = s == 104
        r104 = ratio(104)
        reports["fixed increase", j] = less(times(L2, 3), r104) and less(r104, times(L2, 4))
        rows.append([j, x, save(a), save(b), save(u), save(v), s, save(r104)])
        for r in inverses:
            U, V = add(a, increases[r]), add(b, decreases[r])
            c, f = exponent(U), exponent(V)-1
            assert 0 < f < c
            budgets.append([j, r, save(U), save(V), c, f, c-f])
            reports["gap", j, r] = 292 < c-f < 298
            if r == 100 and x >= 1024:
                prior = add(point(2*x+4), log(point(20000)), times(size, 21))
                reports["upper improvement", j] = less(U, add(prior, times(L2, -30)))
                reports["lower improvement", j] = less(point(2*x-1276), add(V, times(L2, -1700)))
        reports["reduction", j] = budgets[-1][-1]+2 == budgets[-5][-1]
    for name in observed:
        reports["first below .01", name] = observed[name][:1] == [11]
    for r in inverses:
        values = {row[-1] for row in budgets if row[1] == r}
        reports["spread", r] = all(abs(a-b) <= 2 for a in values for b in values)
    return rows, budgets, reports


def check(file, columns, expected, count):
    with (BASE / file).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == columns.split(), file
        data = list(reader)
    assert len(data) == len(expected) == count
    for i, row in enumerate(expected):
        assert data[i] == list(map(str, row)), (file, i+1)


def main(details):
    global PRECISION, S, L2
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    margins()
    for PRECISION in (176, 352, 704):
        S = 1 << PRECISION
        L2 = series(2, 1)
        try:
            cores, budgets, reports = compute()
            break
        except Undecided as why:
            print("unresolved at", PRECISION, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons.")
    check("cores.csv", "j X a b1 u v s R104", cores, 19)
    check("budgets.csv", "j r U V c f gap", budgets, 95)
    if details:
        for row, cost in zip(cores, budgets[1::5], strict=True):
            print("X", row[1], "first doubling", row[6], "99% exponents f c", cost[5], cost[4])
    print("375 checked 19 core and 95 budget bounds at", PRECISION, "bits")
    print(len(reports)-sum(reports.values()), "missed forecasts")
    for key, ok in reports.items():
        if not ok:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
