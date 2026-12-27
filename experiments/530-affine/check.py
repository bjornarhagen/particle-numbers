"""530. Replay with a binary grid and relative peak coordinates."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
Z = 2**432
GUARD = F(1, 10**70)


def angle(d):
    assert 481*d**481 > Z
    return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(240))


PI = F(4*((angle(2)+angle(3))*Z//1), Z)
T = 5*PI/4
CAP = 15_811_300_000
WEIGHT = F(12772585, 10**7)


def out(value, scale):
    u = (value-GUARD)*scale//1
    assert u == (value+GUARD)*scale//1
    return u


def up_root(v):
    x = isqrt(v*Z**2//1)
    assert x*x <= v*Z**2 < (x+1)**2
    return F(x+1, Z)


def rise(v):
    assert 0 <= v <= 2
    t, z, s = Z, v*Z//1, Z
    for j in range(1, 178):
        t = t*z//(Z*j)
        s += t
    return F(s, Z)


def log_ratio(high, low):
    assert high > low > 0
    a = (high-low)/(high+low)
    assert a < F(1, 60)
    t = a*Z//1
    w = t*t//Z
    v = 0
    for j in range(1, 80, 2):
        v += t//j
        t = t*w//Z
    return F(4*v, Z)


def bounds():
    assert 8*2**178*Z < factorial(178) and 60**81 > Z*10
    k = F(4*10**6)
    h = 1/up_root(k)
    conversion = up_root(F(125, 8))
    noise = 1/up_root(10**21)
    minimum = (1+7481/k)/k**2
    assert minimum+GUARD < F("1.002")/k**2 < F(".003")*noise-GUARD
    assert 2*CAP*noise+GUARD < F(".999999")
    assert 1/rise(PI/(2*k-F(".5")))-F("2.003")*noise-GUARD > F(".999999")
    assert (1+10/k)+6*k*noise+GUARD < 2
    assert rise(F(2))+GUARD < F(200, 27)
    mult = 2/(1-F("2.003")*noise*F(200, 27))
    assert mult+GUARD < F("2.000002")
    assert F("4.01")*h+mult*F("2.003")*F(227, 27)/conversion+GUARD < 10
    assert F("5.71") > (3*PI/2+T/4)/(1-1/(4*k))+GUARD
    assert (PI/2-T/4)/(1+1/(4*k))-GUARD > F(".58") > 10*h
    assert 4-T > (2*PI+T/4)/(k-F(".25"))+2/k+GUARD
    lower = PI*4*k/(4*k+1)-20*h
    upper = PI*8*k/(4*k-1)+20*h
    assert F("3.131")+GUARD < lower < upper < F("6.294")-GUARD
    assert upper+10*h+GUARD < F("6.3")
    assert (F("19.8")+h)**2*upper/2+GUARD < 400*PI
    assert F("28.4")**2*(lower/2-upper**2/(8*k))-GUARD > 400*PI
    assert F("28.4")*PI*4*k/(4*k-1)+GUARD < 90
    assert T+F("8.3")/k+90*h+GUARD < 4
    reciprocal_gap = F(200, 27)*(rise(45*h)-1+4/k**2)
    assert reciprocal_gap+GUARD < F(".2")
    differential = F("8.1")*h+mult*(F(400, 27)+F(".2006"))/conversion
    assert differential+GUARD < F("7.7")
    gap = PI*4*k/(4*k+1)-F("7.7")/(F("19.8")*k)
    assert gap-GUARD > F("3.14")
    assert F("7.7")*(4*k+1)/(F("19.8")*4*k*F("3.14"))+(
        F("6.3")/k+45*h)/4+GUARD < F(".132")
    assert 10*h+(F("6.294")*F(".4")+F("6.3")/4)/k+GUARD < F(".006")
    joint = (F(268, 100)-F(15394029, 10**7)-F(1366614, 10**7))/4
    assert joint+WEIGHT*F(".068")-GUARD > PI/16+F(".116005")
    assert F(25, 32) < 1+1/k**4


def decode(n, m, h0, h1):
    x = log_ratio(F(1), h0)
    dt = log_ratio(h0, h1)
    assert dt > F(1, 10**5)
    r = PI*m/dt
    assert abs(5*r-2*n)+GUARD < 2
    accepted = []
    for guess in range(max(n-1, 10**7), n+2):
        raw = x*r+(guess % 2)*PI/2
        j = (raw/PI)//1
        distance = min(abs(raw-i*PI) for i in (j, j+1))
        spacing = abs(5*r-2*guess)
        test = (PI-4*distance)/4+WEIGHT*(1-spacing)/5
        assert abs(spacing-2) > GUARD and abs(test) > GUARD
        if spacing < 2 and test > 0:
            accepted.append(guess)
    return accepted[0] if len(accepted) == 1 else 0


def samples(n):
    k = F(2*n, 5)
    scale = rise(T/2)
    eps = up_root(F(1, n**3))
    assert 2/k**2+GUARD < F(".01")*eps
    assert PI/2 > 10/up_root(k)+GUARD
    for gain in (1, CAP):
        for idx in range(16):
            e, d, p, q = [1 if idx & mask else -1 for mask in (8, 4, 2, 1)]
            # Subtract the dark level, then cancel the gain before dividing.
            denom = 1+(e-d)*eps
            def height(jump, bias):
                y = PI*(3+2*jump)/(2*k)
                envelope = 1/rise(y/2)
                h = (envelope+scale*(F(99, 100)*bias-d)*eps)/denom
                # Check the raw value needed from the measured maximum.
                adjusted = h*denom/scale+d*eps
                assert abs(adjusted-envelope/scale)+2/k**2+GUARD < eps
                return h
            first = height(0, p)
            deficit = 1-first
            assert deficit > F(1, 10**13)
            m2 = 400*PI/deficit
            m = isqrt(m2//1)
            assert m*m+GUARD < m2 < (m+1)**2-GUARD
            last = height(m, q)
            result = decode(n, m, first, last)
            yield [n, gain, e, d, p, q, m, out(first/scale, 10**35),
                   out(last/scale, 10**35), result]


def limits(ratio):
    n = 10**7
    delta = 2*ratio*up_root(F(1, n**3))
    width = 2*ratio*up_root(F(1, (n+1)**3))
    trigger = 1-F(1, 10**6)-delta
    copy = width-1-F(25, 2*n*n)
    assert min(abs(trigger), abs(copy)) > GUARD
    return [ratio, out(trigger, 10**12), out(copy, 10**12),
            int(trigger > 0), int(copy > 0)]


def compare(name, columns, rows):
    with (HERE/name).open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == columns.split()
        for i, row in enumerate(rows, 2):
            actual = next(reader)
            assert actual == list(map(str, row)), (name, i, row, actual)
        assert next(reader, None) is None


def replay(verbose):
    bounds()
    tests = [row for power in (7, 10, 13) for row in samples(1+10**power)]
    checks = [limits(x) for x in (1, 10**9, CAP, 15_811_400_000, 10**12)]
    compare("tests.csv", "n G e d p q m b bprime recovered", tests)
    compare("controls.csv", "Q trigger copy recovery ambiguity", checks)
    missed = [row[:6] for row in tests if row[-1] != row[0]]
    missed += [r for j, r in enumerate(checks) if r[-2:] != [int(j < 3), int(j >= 3)]]
    if verbose:
        print("530 triggered and copying margins in trillionths", checks[2][1], checks[3][2])
        print("530 waits", sorted({row[6] for row in tests}))
    print("530 verified", len(tests), "measurements", len(checks), "controls")
    print("530 missed forecasts", missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
