"""Audit the line mode, transfer errors, delay brackets and reading windows."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT = 10**9


def grid():
    for k, d, t in product(range(-2, 3), repeat=3):
        z = 1-t*t
        potential = k*k+2*d*d*z
        # Components of q/√2 after two derivatives and removal of the phase.
        assert -k**3-2*k*d*d*z == -potential*k
        assert -k*k*d*t-2*d**3*t*z == -potential*d*t
        c = 4*k*k-d*d
        b = 2*d*k
        a = 6*d*k
        e = 3*d*d
        for u, v in ((1, 0), (0, 1)):
            # Divide s and st and their derivatives by the common factor s.
            x, y = u, v*t
            dx, dy = -d*t*u, d*(2*z-1)*v
            xx, yy = d*d*(1-2*z)*x, d*d*(1-6*z)*y
            hxx = 4*k*k-potential
            hxy = 4*k*d*t
            hyy = 4*d*d*t*t-potential
            real = (k*k+hxx)*x-xx+2*k*dy+hxy*y
            imag = (k*k+hyy)*y-yy-2*k*dx+hxy*x
            assert (real, imag) == (c*u+b*v, t*(a*u+e*v))
        assert c*e-a*b == -3*d**4
        assert c+e == 4*k*k+2*d*d
    for k in range(-2, 3):
        d2 = F(1-3*k*k, 2)
        assert 4*k*k-d2+3*d2 == 1+k*k


def exponential(x):
    step = x/64
    assert 0 < step < F(1, 2)
    value = F(1)
    for n in range(22, 0, -1):
        value = 1+step*value/n
    top = value+2*step**23/factorial(23)
    for _ in range(6):
        value, top = value*value, top*top
    return value, top


def margins():
    assert 141*2**30 < 151566170*1000 < 151566898*1000 < 142*2**30
    assert 151566170+151566898 == 2*151566534
    assert 364*10**7 < 4*2**30
    assert 2*685**2+3*142**2 < 10**6 < 2*686**2+3*141**2
    k, d, D = F(".142"), F(".685"), F(".686")
    y, Y, h = F(".44"), F(".46"), F(".33")
    assert y*y+(1+k*k)*y < 3*d**4
    assert Y*Y+Y > 3*D**4
    assert h*(3*d*d+y) > 6*k*D and 4*(1+h*h) < 9
    assert 1414**2 < 2*10**6 < 1415**2
    assert 1-k*k-F(1, 2*10**6) > F(".97")
    assert 4*F("1.414")*2*F(".97") > 10 and 8*F("1.414") > 10
    half = F(88, 7)
    assert 12 < half < 13
    assert exponential(25*d)[0]*4 > 10**8
    assert exponential(F("1.415")*half)[1] < 60_000_000
    assert exponential((F("1.415")-d)*half)[1] < 10_000
    assert exponential(d)[0]*51 > 100
    assert F(60_000_000*4, 10**14) == F(".0000024")

    # Express the three contributions and the copy error in millionths.
    root, e = 5000, 25_000_000
    assert root*root == e
    central = F(18*4, 10**4)
    adjacent = 18*((F("2.4")+10)/root+F(1, 25)*(1+F(2, root)))
    others = 9*10**6*(1+F(1, root))/(e-1)
    assert central+adjacent+others < F("1.2") and 26*12**2 < 70**2
    copies = F(6*root*10**6, e-1)
    assert copies < 10000 and 26*copies**2 < 7000**2
    assert 2*(3+h*h) < 3*d*F("1.993")**2
    assert 2*D**2 < 1 and 2*F(".75")**2 > F("1.007")**2
    assert 7 < 16*y and 16**2+7*16 < 20**2
    assert 16**2+25*16*20 < 25*30**2
    assert 30 < 990000 and 16**2+990000**2 < 10**12
    assert F(".99")*(8-F(".4")) > 7
    assert 3*k < F(".64")*d and 2*k*(Y+9*D*D) < 2*y+1
    assert 6*D+F("1.92")*k+h*(1+9*k) < 9*d*d+3*y
    assert (F("1.32")+F("1.64")*h)*half < 25
    assert 26*28**2*4**2 < 600**2
    assert 16*d > 9
    assert 4*(y-F(".000008"))+F(".25") > 1
    assert 4*(Y+F(".000008"))+F(".25") < F("1.5")**2
    assert 2*2 < 3**2
    assert 3*(7000+60+16)+2*(2*8+10000) < 2*21000
    assert (30000-21000)*1024 > 6*10**6
    assert 2*(3*(2-k*k))**2 > 8**2

    inv = 2**80
    c, H = 24, 1024
    assert c == 16+4*2 and 6 < 44
    p = 160*c**3*H**2
    assert inv > 32*c*H and inv*c*H > p
    assert inv > 256*(p+1) and inv > 3*2**31
    assert inv > 80*(5*p+39) and c*inv**2 <= 2**200


def rows(name, fields, count):
    with (ROOT/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        data = list(reader)
    assert len(data) == count
    return data


def old_bound(gamma, x, up):
    def value(n):
        return x*n*n-UNIT*(gamma*n+UNIT)

    low, high = 0, 512*UNIT
    assert value(low) < 0 < value(high)
    while high-low > 1:
        mid = (low+high)//2
        if value(mid) > 0:
            high = mid
        else:
            low = mid
    return high if up and value(low) < 0 else low


def brackets(misses, details):
    k2 = F(151566534**2, 2**60)

    def eigen(n):
        y = F(n, UNIT)
        return 4*y*(y+1+k2)-3*(1-3*k2)**2

    table = rows("spectrum.csv", "j u9 v9 lower9 upper9", 13)
    for j, row in enumerate(table, -6):
        saved, u, v, low, high = map(int, row)
        assert saved == j and 0 < u < v and v > 8001
        assert eigen(u+8000) <= 0 < eigen(u+8001)
        assert eigen(v-8001) < 0 <= eigen(v-8000)
        if j == -6 and v-u >= 17_000:
            misses.append("eigenvalue width")
        gamma = F(2)**j

        def rate(n, x):
            return x*n*n-gamma*n*UNIT**2-UNIT**3

        a = old_bound(gamma, F(491, 1000), False)
        b = old_bound(gamma, F(4, 25), True)
        assert 0 < a < low < high < b
        assert rate(low, v) <= 0 < rate(low+1, v)
        assert rate(high-1, u) < 0 <= rate(high, u)
        if b-a <= 20_000*(high-low):
            misses.append(("shrink factor", j))
        if j == -1 and high-low >= UNIT//10_000:
            misses.append("half damping")
        if details:
            print("j", j, "eigenvalue and rate bounds in billionths", u, v, low, high,
                  "width ratio", F(b-a, high-low))


def readings(misses, details):
    table = rows("windows.csv", "radius threshold first count", 12)
    variable = F(6)
    counts = [0]
    for radius, (saved, raw, first, count) in enumerate(table, 1):
        variable *= F(51, 100)
        threshold = variable+F(3, 100)
        assert int(saved) == radius and str(threshold) == raw
        cutoff = 16*(threshold+F(1, 100))
        index = 1+cutoff.numerator//cutoff.denominator
        size = max(0, 17-index)
        assert int(first) == (index if size else -1)
        assert int(count) == size and counts[-1] <= size <= 16
        counts.append(size)
        if details:
            print("radius", radius, "threshold", threshold, "passing", count)
    for j, radius in ((1, 9), (4, 5), (16, 3)):
        if not counts[radius-1] < 17-j <= counts[radius]:
            actual = next((r for r, n in enumerate(counts) if n >= 17-j), None)
            misses.append(("window", j, actual))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    grid()
    margins()
    misses = []
    brackets(misses, details)
    readings(misses, details)
    print("369 checked 13 spectrum rows, 12 reading windows, identities and margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
