"""535. Recheck by a binary grid, reciprocal exponential and range-reduced log."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
Z = 2**340
GUARD = F(1, 10**51)
CAP = F(5, 8)


def angle(d):
    assert 381*d**381 > Z
    return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(190))


PI = F(4*((angle(2)+angle(3))*Z//1), Z)
T = 5*PI/4


def marker():
    assert 8*2**141*Z < factorial(141)
    term, s = Z, Z
    z = T*Z//2
    for i in range(1, 141):
        term = term*z//(Z*i)
        s += term
    return F(Z, s)


LIGHT = marker()


def small_log(x):
    assert 1 <= x <= 2
    z = (x-1)*Z//x
    term = z
    s = 0
    for i in range(1, 386):
        s += term//i
        term = term*z//Z
    return F(s, Z)


LOG2 = small_log(F(2))


def log(x):
    x = F(x)
    assert 1 <= x <= 16
    count = 0
    while x > 2:
        x /= 2
        count += 1
    return count*LOG2+small_log(x)


def reciprocal_root(n):
    r = isqrt(Z*Z//n)
    assert n*r*r <= Z*Z < n*(r+1)**2
    return F(r, Z)


def cell(x, up=False):
    s = -1 if up else 1
    a = (s*x*10**9-GUARD*10**9)//1
    assert a == (s*x*10**9+GUARD*10**9)//1
    return s*a


def inequalities():
    assert 2**385 > Z
    assert F(".14") < LIGHT-GUARD and LIGHT+GUARD < F(".141")
    # Profile speed v and first derivative w obey
    # v'' = -16v/25, v''' = -16w/25, and v²|w| <= .25² .2 sqrt(4/27).
    v, w, h = F(1, 4), F(1, 5), F(16, 25)
    assert v**4+w**2 <= v**2
    assert (3*v*w)**2+(v*(h+v*v))**2 <= v**2
    assert F(4, 27) < F(39, 100)**2
    real = v**4+4*h*v*v
    assert real > 3*w*w
    imag = w*(h+6*v*v*F(39, 100))
    assert real**2+imag**2 < v**2
    n = 10**7
    assert 50*PI*reciprocal_root(n)/(1-CAP/n)+5*F(1, n)+T+GUARD < 4
    assert 25*F(1, n)+F(2, 5)*reciprocal_root(n)+GUARD < 1
    assert F(25, 2)*reciprocal_root(n)+GUARD < 1
    assert (n-1)**2 > 40**2*n
    assert F(266, 10)**2 > 16**2*F(5, 2)
    assert F(308, 10)**2 < 20**2*F(5, 2)


def trial(n, ratio, code):
    width = F(code, 1000)
    # Simplify the three terms to make their monotonicity explicit.
    peak = F(25, 2)*reciprocal_root(n)
    angle = CAP*(20*PI)**3*5/(6*n*(1-CAP/n)**4)
    excess = max(0, width-CAP)
    clipped = 25*PI*excess/(1-width/n)**2
    charge = LIGHT*(peak+angle+clipped)
    stretch = F(25*ratio, 16)*((1+width/(n*ratio))/(1-width/n))**2
    output = log(stretch)/2
    input_length = width*log(ratio)
    gap = input_length-output
    assert min(abs(gap), abs(1-charge)) > GUARD
    flags = int(gap > 0 and charge < 1)
    row = [n, ratio, code, cell(charge, True), cell(input_length),
           cell(output, True), cell(gap), flags]
    expected = {500: (), 625: (6, 10), 715: (3, 6, 10), 716: (3, 6, 10)}
    missed = (charge > 1) != (code == 716) or (gap > 0) != (ratio in expected[code])
    return row, missed


def reference(code, power):
    threshold = F(3, 8)-F(code, 2500)/(PI*LIGHT)
    margin = power-threshold
    assert abs(margin) > GUARD
    forced = int(margin > 0)
    row = [code, power.numerator, power.denominator, cell(margin), forced]
    return row, forced != int(power >= (F(3, 8) if code == 1 else F(2, 7)))


def verify(filename, header, data):
    with (HERE/filename).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for i, (expected, _) in enumerate(data, 2):
            got = next(rows)
            assert got == list(map(str, expected)), (i, got, expected)
        assert next(rows, None) is None
    print("535", filename, len(data), "rows,", sum(x[-1] for x, _ in data), "forced")
    print("535 missed forecasts", [x for x, miss in data if miss])


def audit(details):
    inequalities()
    tests = [trial(n, r, d) for n in (10**7, 10**9, 10**12) for r in (2, 3, 6, 10)
             for d in (500, 625, 715, 716)]
    controls = [reference(a, F(g)) for a in (1, 100)
                for g in ("1/4", "9/32", "2/7", "3/10", "3/8", "1/2", "3/4")]
    verify("tests.csv", "N r d1000 cost input output gap forced", tests)
    verify("controls.csv", "a100 num den margin forced", controls)
    if details:
        print("535 first finite certificate", next(x for x, _ in tests if x[-1]))
        print("535 closest absolute power margin in billionths",
              min(abs(x[-2]) for x, _ in controls))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
