"""Check the exact span by substitution and bound every local cutoff independently."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
X = F(12566370614, 10**9), F(12566370615, 10**9)


def grid():
    for a, b, rho, y in product(range(-2, 3), repeat=4):
        c = 2-a-b
        h, d = F(a+b, 2), F(b-a, 2)
        delta, t, s = c-b, b-rho, c-rho
        speed = rho*(rho-2)+a*b+c*(a+b)
        assert speed-a*b == s*(a+b-rho)
        inverse = (rho-a)*t-(rho-h)*s
        gap = (c-a)*(c-b)
        assert gap == 2*c*(c-1)+a*b
        assert inverse == F(3*c-2, 2)*s-gap
        assert (rho+h)*s+speed-a*b == 3*h*s
        # Expand f³ MW in Q and iQ' before replacing iQ' by T−jQ/C.
        real = -2*s*s-2*c*(c-1)-speed-inverse  # coefficient after removing j/C
        other = -2*(c-1)*rho-a*b-inverse
        assert real-other == -3*s*s and other == -h*s
        assert 3*h-h == a+b
        assert 3*a*b-3*h*h == -3*d*d

        # In quadratic terms use y² = 3D²−2Hy.
        y2 = 3*d*d-2*h*y
        assert 3*h*h-2*h*y-y2 == 3*a*b
        assert -3*h*(h-y)+3*a*b == y*h-y2
        assert h-(h-y) == y
        assert -h*(h-y)+a*b == (h*y-y2)/3
        assert (h-y)-h == -y
        # Density in powers of r, after clearing 2C.
        assert 2*c*rho*s == 2*c*delta*b+2*c*(b-delta)*t-2*c*t*t
        assert -4*s == -4*delta-4*t
        assert c*(a+b-rho)-a*b == a*delta+c*t


def radical(x, side):
    assert x >= 0 and side in (0, 1)
    unit = 10**12
    q = x*unit**2
    low, high = 0, unit
    while high*high <= q:
        high *= 2
    while high-low > 1:
        m = (low+high)//2
        if m*m > q:
            high = m
        else:
            low = m
    assert low*low <= q < high*high
    return F(high if side and q > low*low else low, unit)


def coefficients():
    k = [F(n, 2**30) for n in (151566170, 151566898)]
    delta = [F(1, 10**7), F(1, 10**6)]
    assert X[0]**2 > 16*6*10**7*delta[0]

    def pair(f):
        return f(0, 1), f(1, 0)

    a = pair(lambda i, j: 2*k[i]**2)
    b = pair(lambda i, j: 1-(k[j]**2+delta[j]/2))
    c = pair(lambda i, j: 1+delta[i]/2-k[j]**2)
    g = pair(lambda i, j: b[i]-a[j])
    m = pair(lambda i, j: 1-3*k[j]**2)
    h = pair(lambda i, j: (2-c[j])/2)
    current = pair(lambda i, j: radical(a[i]*b[i]*c[i]/2, i))
    y = pair(lambda i, j: radical(h[i]**2+3*g[i]**2/4, i)-h[j])
    rate = pair(lambda i, j: (F(1, 2)+radical(F(1, 4)+4*y[i], i))/(2*y[j]))
    slope = pair(lambda i, j: (3*h[i]+y[i])*c[i]/(2*current[j]))
    w = pair(lambda i, j: 1+y[i]/2)
    assert slope[0]**2 > w[1]
    z = pair(lambda i, j: slope[i]+radical(slope[i]**2-w[j], i))
    first = pair(lambda i, j: 1/z[j])
    second = pair(lambda i, j: z[i]/w[j])
    r = pair(lambda i, j: 3*current[i]/(3*c[j]*h[j]+c[j]*y[j]))
    diff = pair(lambda i, j: r[i]-current[j]/(b[i]*c[i]))
    n = pair(lambda i, j: b[i]*delta[i]*diff[i]**2)
    v = pair(lambda i, j: r[i]*r[i])
    u = pair(lambda i, j: F(1, 2)-2*current[j]*r[j]/c[i]+(b[i]-delta[j])*v[i])
    assert 0 < delta[0] < delta[1] < b[0] and max(g[1], m[1]) < 1
    for p, q in (a, b, c, g, m, h, current, y, rate, first, second, r, diff, n, u, v):
        assert 0 < p < q
    assert u[0] > 2*v[1]
    return (y, rate, first, second), (g[1], m[0], delta[1], n, u, v,
                                      radical(g[0]/2, 0), radical(m[1]/2, 1))


def half_length():
    def lower(denom):
        return sum(F((-1)**k, (2*k+1)*denom**(2*k+1)) for k in range(106))

    lo = 16*(lower(2)+lower(3))
    err = 16*sum(F(1, 213*q**213) for q in (2, 3))
    assert err < F(1, 2**160) and X[0] < lo < lo+err < X[1]


def floor(x):
    return x.numerator//x.denominator


def hyperbolic(t):
    if not t:
        return F(0), F(0)
    arg = t/32  # exp(2t) with the argument divided by 64
    assert 0 < arg < F(1, 2)
    scale = 10**15
    for count in (48, 80, 144, 256):
        poly = F(1)
        for k in range(count, 0, -1):
            poly = 1+arg*poly/k
        tail = 2*arg**(count+1)/factorial(count+1)
        precision = 2**(6*count)
        # Outward bounds before the squarings keep the rational sizes small.
        a = F(floor(precision*poly), precision)
        b = F(-floor(-precision*(poly+tail)), precision)
        for _ in range(6):
            a *= a
            b *= b
        assert 0 < b-a < F(1, 2**160)
        n = floor(scale*(a-1)/(a+1))
        if n*(a+1) < scale*(a-1) and scale*(b-1) < (n+1)*(b+1):
            return F(n, scale), F(n+1, scale)
    raise ArithmeticError("tanh rounding still open")


def integrals(data):
    g, m, delta, n, u, v, h, q = data
    end = {a: [hyperbolic(a*X[i])[i] for i in (0, 1)] for a in (h, q)}
    result = []
    for radius in range(13):
        bounds = []
        for i, (a, coeff) in enumerate(((q, m), (h, g))):
            start = hyperbolic(a*radius)
            second = coeff*(end[a][i]-start[1-i])/a
            upper, lower = end[a][1-i], start[i]
            fourth = (coeff**2*(upper-lower)/a
                      * (1-(upper**2+upper*lower+lower**2)/3))
            assert min(second, fourth) > 0
            residual = u[i]*second-v[1-i]*fourth
            if i == 0:
                residual = max(0, residual-u[0]*(X[1]-radius)*delta/2)
            bounds.append(n[i]*(X[i]-radius)+residual)
        assert 0 < bounds[0] < bounds[1]
        result.append(bounds)
    return result


def read(name, header, length):
    with (BASE/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        data = [tuple(map(int, row)) for row in reader]
    assert len(data) == length
    return data


def checked(pair, fields, scale):
    x, y = pair
    a, b = fields
    assert 0 < a < b
    assert a <= scale*x < a+1 and b-1 < scale*y <= b


def check_roots(pairs, misses, details):
    header = "y_lo9 y_hi9 rate_lo9 rate_hi9 z1_lo9 z1_hi9 z2_lo9 z2_hi9 decision"
    row, = read("roots.csv", header, 1)
    assert len(row) == 9
    previous = [(450798566, 450814567), (2143807712, 2143859036),
                (71681*1000, 71751*1000), (11373552*1000, 11384579*1000)]
    for i, values in enumerate(pairs):
        a, b = row[2*i:2*i+2]
        checked(values, (a, b), 10**9)
        assert previous[i][0] < a < b < previous[i][1]
        if b-a >= (3000, 10000, 2000, 200000)[i]:
            misses.append(("width", i+1))
    target = 182*10**9
    sign = int(target < 16*row[4] or target > 16*row[7])
    sign -= int(16*row[5] < target < 16*row[6])
    assert sign == row[8]
    if sign != -1:
        misses.append(("slope", sign))
    if details:
        print("rate and slope checks", row)


def check_windows(area, misses, details):
    header = "radius d_lo6 d_hi6 read_lo6 read_hi6 prior_lo6 prior_hi6"
    table = read("windows.csv", header, 12)
    eta = F(1, 100)
    for radius, row in enumerate(table, 1):
        assert len(row) == 7 and row[0] == radius
        d = [radical(area[radius][i]/area[0][1-i], i) for i in (0, 1)]
        assert 0 < d[0] < d[1] and d[1]**2 < 1-eta**2
        read_cut = [x+eta for x in d]
        prior = [x*radical(1-eta**2, i)+eta*radical(1-x**2, i)
                 for i, x in enumerate(d)]
        for position, pair in zip((1, 3, 5), (d, read_cut, prior), strict=True):
            checked(pair, row[position:position+2], 10**6)
            assert row[position+1] < 10**6
        if details:
            print("window and cutoffs in millionths", *row)
    assert table[0][2] < 980000
    if table[0][6] >= table[0][3]:
        misses.append("overlap")
    for index, label in ((3, "reading"), (5, "prior")):
        if table[0][index+1] >= 700000:
            misses.append((label, 1))
        if table[2][index+1] >= 200000:
            misses.append((label, 3))
        for row in table[:7]:
            if row[index] <= 20000:
                misses.append(("first below .02", label, row[0]))
        if table[7][index+1] >= 20000:
            misses.append(("first below .02", label, 8))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    grid()
    half_length()
    rates, data = coefficients()
    misses = []
    check_roots(rates, misses, details)
    check_windows(integrals(data), misses, details)
    print("373 checked 1 root row, 12 windows, span identities and margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
