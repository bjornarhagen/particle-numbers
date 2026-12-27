"""538. Independent replay on a binary grid using squared ranges."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
Z = 2**342
GUARD = F(1, 10**55)


def arc(d):
    assert 381*d**381 > Z
    return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(190))


PI = F(4*((arc(2)+arc(3))*Z//1), Z)
MARK = PI*5/4


def exponential(x):
    assert 0 <= x <= 3 and factorial(171) > 21*3**171*Z
    s = t = Z
    a = x*Z//1
    for j in range(1, 171):
        t = t*a//(Z*j)
        s += t
    return F(s, Z)


def local_log(x):
    assert 1 <= x <= 2 and 2**394 > Z
    z = (x-1)*Z//x
    s = 0
    for i in range(394, 0, -1):
        s = Z//i+z*s//Z
    return F(s*z, Z*Z)


LOG2 = local_log(F(2))


def log(x):
    e = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**e:
        e -= 1
    assert 0 <= e < 500
    return e*LOG2+local_log(x/2**e)


def low(x):
    v = (x-GUARD)*10**9//1
    assert (x+GUARD)*10**9//1 == v
    return v


def checks():
    # ξ at the largest allowed absolute value. The second harmonic
    # has squared frequency 16/25 in physical distance.
    p, v, h = F(6, 25), F(24, 125), F(16, 25)
    assert p**2 < F(1, 16) and p**4+v*v < F(1, 16)
    assert (3*p*v)**2+(h*p+p**3)**2 < F(1, 16)
    assert p**4+4*h*p**2 >= 3*v*v and F(4, 27) < F(".39")**2
    assert (p**4+4*h*p**2)**2+(h*v+6*p*p*v*F(".39"))**2 < F(1, 16)
    n = F(10**12)
    # Gate checks, including the transition through .10.
    assert (F("4.7")-MARK)*(2*n/5+F(".24"))+PI/2+GUARD < n*PI/10
    assert (5-MARK)*(2*n/5-F(".24"))-PI/2-GUARD > n*PI/10
    assert 1/exponential(MARK/2-PI/(4*(2*n/5-F(".25"))))+GUARD < F(".141")
    assert (F(".5")+230/n)**2*F(".141")+F(1, 10**18) < F(".04")
    assert F(".10")+F(1, 10**18)+GUARD < 1/exponential(MARK/2)
    assert F(".333")*(1-F(".315")**2/2) > F(".315")
    assert PI+GUARD < F(".315")*(10-6/n)
    assert PI-GUARD > F(".6")
    # Exclude short waits. Bound 2 sqrt(2) by 2.829.
    assert F("2.829")**2 > 8
    length = MARK/(500*exponential(MARK/2)*(1-F(".6")/n))+1/n
    assert length*F("2.829")+GUARD < F(".0032")
    assert 3*n*LOG2/(5*n+3)-F(".00384")-LOG2/2-GUARD > F(".06")
    assert 280*LOG2+GUARD < 85*log(F(10))


def row(n, j):
    wanted = j*(3*n*LOG2/(5*n+3)-F(384, 10**5))
    top = n*2**j
    ratio = F(333*(5*n+3), 10*n)/PI
    room = log(top*ratio*ratio)/2
    difference = wanted-room
    assert abs(difference) > GUARD
    return n, j, low(wanted), -low(-room), low(difference), int(difference > 0)


def costs(n):
    z = F(isqrt(Z**2//n)+1, Z)
    assert n*(z-F(1, Z))**2 <= 1 < n*z*z
    charge = F(1, 2)+1375000*z/exponential(MARK/2)
    tail = (1+F(230, n))**2/exponential(F(47, 20))+z**3
    assert min(abs(charge-1), abs(tail-F(".10"))) > GUARD
    return (n, -low(-charge), -low(-tail), int(charge < 1 and 10*tail < 1)), 10*tail < 1


def verify(name, headings, expected):
    with (ROOT/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == headings.split()
        for i, values in enumerate(expected, 2):
            actual = tuple(map(int, next(reader)))
            assert actual == values, (i, values, actual)
        assert next(reader, None) is None


def audit(verbose):
    checks()
    tests = [row(n, j) for n in (10**12, 10**14, 10**16)
             for j in (250, 270, 280, 300, 320, 350)]
    controls, dark = zip(*(costs(n) for n in (10**10, 10**11, 10**12, 10**14, 10**16)))
    verify("tests.csv", "N J required available gap forced", tests)
    verify("controls.csv", "n cost dark passes", controls)
    expected = (0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1)
    misses = [r for r, flag in zip(tests, expected) if r[-1] != flag]
    misses += [r for i, r in enumerate(controls) if r[-1] != int(i >= 2) or not dark[i]]
    if verbose:
        print("538 first gap in billionths", tests[2][-2])
        print("538 cost and dark bound at one trillion", controls[2][1:3])
    print("538 checked", len(tests), "ranges and", len(controls), "controls")
    print("538 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
