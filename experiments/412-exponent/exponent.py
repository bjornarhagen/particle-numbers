"""412. Certify angle-averaged rates and propagate the two signed counters."""
import csv
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path


HERE = Path(__file__).resolve().parent
T = 10**20
PREC = 1 << 448
GRID = 10**9
PI = F("3.14159"), F("3.14160")
HEADERS = ("d F_lo F_hi U_hi R_lo R_hi", "a b m mean scaled fixed_ratio")


def constants():
    def atan(k):
        return sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(24))

    x, y = atan(5), atan(239)
    assert PI[0] < 16*x-4*(y+F(1, 49*239**49))
    assert 16*(x+F(1, 49*5**49))-4*y < PI[1]
    assert 1+1+F(1, 2)+F(1, 6)+F(1, 24) > F(27, 10)
    assert F(27, 10)**14 > 10**6 and F(1, 1-F(1, 8)) < 2


def up(a, b):
    return -(-a//b)


def log_bounds(n, d):
    """Scaled bounds for log(n/d), d <= n <= 2d."""
    assert d <= n <= 2*d
    lo = (n-d)*PREC//(n+d)
    hi = up((n-d)*PREC, n+d)
    a, b = lo, hi
    lower = upper = 0
    for j in range(1, 122, 2):
        lower += a//j
        upper += up(b, j)
        a = (a*lo*lo) >> 896
        b = up(b*hi*hi, PREC**2)
    return 2*lower, 2*upper+4*up(b, 123)


LN_TWO = log_bounds(2, 1)


def nodes(i, d):
    if i == 0:
        return 0, T
    base = 2*d
    assert 0 < i <= 14*base
    # Taylor through 160 for exp(i/base), then apply (t+1/t)/2.
    n = b = 1
    for j in range(160, 0, -1):
        b *= j*base
        n = n*i+b
    n1, b1 = n*161*base+2*i**161, b*161*base
    assert n1*b > n*b1 > b*b1
    left, right = (n*n+b*b, 2*n*b), (n1*n1+b1*b1, 2*n1*b1)
    reciprocal = T*right[1]//right[0]
    assert reciprocal == T*left[1]//left[0]
    values, levels = [], []
    for x, y in (left, right):
        k = 0
        while x >= 2*y:
            y *= 2
            k += 1
        levels.append(k)
        low, high = log_bounds(x, y)
        values.append(((low+k*LN_TWO[0])*T//PREC, (high+k*LN_TWO[1])*T//PREC))
    assert levels[0] == levels[1]
    assert values[0][0] == values[1][1]
    return values[0][0], reciprocal


def chord(i, j, a):
    if i == j:
        return 0
    # Search for the first nonpositive slope of the gap.
    rise = a[i]-a[abs(j)]
    run = i-j
    lo, hi = max(j, 0), i
    while lo < hi:
        mid = (lo+hi)//2
        if rise <= run*(a[mid+1]-a[mid]):
            hi = mid
        else:
            lo = mid+1
    return a[abs(j)]+(lo-j)*rise//run-a[lo]


def weights(b):
    # Omit 1/(6*d*T). Each tuple is a lower and upper weight.
    w = []
    for i in range(len(b)):
        total = count = 0
        for j in [i-1, i+1]:
            if 0 <= j < len(b):
                total += 2*b[i]+b[j]
                count += 3
        w.append((total, total+count))
    return w


def rates(d):
    m = 14*d
    pairs = [nodes(i, d) for i in range(2*m+1)]
    a = [log for log, _ in pairs]
    full = a[::2]
    assert all(left+right >= 2*mid for left, mid, right in zip(full, full[1:], full[2:]))
    w = weights([sech for _, sech in pairs[::2]])
    f_low = f_high = u_high = r_low = r_high = 0
    for i in range(m+1):
        for j in range(i+1):
            count = 1 if i == j else 2
            low = count*w[i][0]*w[j][0]
            high = count*w[i][1]*w[j][1]
            # Each integrand is in units of 1/(2T).
            head = full[i]+full[j]
            f = max(0, head-a[i+j]-a[i-j])
            r = max(0, head-2*a[i])
            u = max(0, chord(i, j, full)+chord(i, -j, full))
            f_low += low*f
            f_high += high*f
            u_high += high*u
            r_low += low*r
            r_high += high*r
    denom = 2*T*(6*d*T)**2
    delta = F(1, 4*d*d)

    def lower(value):
        exact = 4*(1-delta)**2*F(value, denom)/PI[1]**2
        return floor(GRID*(exact-delta-F(2, T)))

    def upper(value, extra=0):
        exact = 4*(1+delta)**2*F(value, denom)/PI[0]**2
        return ceil(GRID*(exact+delta+F(2, T)+extra+F(68, 10**6)))

    return (d, lower(f_low), upper(f_high), upper(u_high, delta/2),
            lower(r_low), upper(r_high, 4*delta))


def bounds(tests):
    constants()
    rows = [rates(d) for d in (8, 16, 32, 64)]
    _, fl, fh, uh, rl, rh = zip(*rows)
    assert max(fl) <= min(min(fh), min(uh))
    assert max(rl) <= min(rh)
    assert uh[-1] < rl[-1], "Unresolved comparison for arbitrary fixed schedules"
    tests["grid"] = 260_000_000 < fl[-1] <= fh[-1] < 270_000_000
    tests["counter"] = 290_000_000 < rl[-1] <= rh[-1] < 310_000_000
    tests["early"] = uh[-2] < rl[-2]
    tests["margin"] = rl[-1]-uh[-1] > 2_000_000
    return rows


def cosh(x):
    return (x+1/x)/2


def cycles(tests):
    rows = []
    for x, y in [(1, 1), (2, 1), (2, 2), (3, 2), (2, F(1, 2)), (3, F(1, 3))]:
        a, b = F(x), F(y)
        h, g, t = a*b, a/b, max(a, b, 1/a, 1/b)
        counts = {(0, 0): 1}
        for m in range(1, 17):
            new = {}
            for (s, r), count in counts.items():
                for w in (-1, 1):
                    state = (s+w, r) if abs(s) <= abs(r) else (s, r+w)
                    new[state] = new.get(state, 0)+count
            counts = new
            assert sum(counts.values()) == 2**m
            if m % 2:
                continue
            mean = sum(n*h**s*g**r for (s, r), n in counts.items()) / 2**m
            scaled = mean/cosh(t)**m
            ratio = mean/(cosh(h)*cosh(g))**(m//2)
            assert 0 < scaled <= 4*(m+1)*t
            if m == 2 or a == b == 1:
                assert ratio == 1
            if a == 2 and b in (2, F(1, 2)) and m in (4, 16):
                tests["ratio", a, b, m] = ratio > 1 if m == 4 and b == 2 else ratio < 1
            rows.append((a, b, m, mean, scaled, ratio))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests = {}
    tables = bounds(tests), cycles(tests)
    assert list(map(len, tables)) == [4, 48]
    for name, columns, rows in zip(("bounds", "cycles"), HEADERS, tables, strict=True):
        with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(columns.split())
            writer.writerows(rows)
        print("412", name, len(rows))
    print("Forecast misses", [k for k, ok in tests.items() if not ok])
