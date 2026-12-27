"""486. Rebuild the sensor observations from the crossing expansion."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = Q(1, 2**150)


def bisect(x, degree):
    lo = 0
    hi = 1 << (x.bit_length()//degree+1)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**degree <= x:
            lo = mid
        else:
            hi = mid
    assert lo**degree <= x < (lo+1)**degree
    return lo


def atan(d):
    power, out = d, 0
    for i in range(220):
        out += W//((2*i+1)*power)
        power *= -d*d
    assert power > W
    return out


PI = Q(4*(atan(2)+atan(3)), W)
A = PI/4
V = Q(5, 4)
R = Q(5, 2)


# All arithmetic is rational apart from π and square root enclosures.
# Grid size 1/W. The two arctangents incur <2^12 ticks total in π.
# Bisection through the integer below W² times each radicand costs
# <2 ticks at roots greater than one. These frequencies exceed 10^5,
# so reciprocal errors contract. The rates use a rationalized increment.
# Before inverting x or the corrected value, the crossing expressions
# have magnitudes <128 and errors <2^60 ticks by the product rule
# (each phase constant <4, inputs <=1 and |v|=5/4). The two final
# denominators exceed 10^-18, costing under 2^124 amplification.
# The other scales n² and n(2n+1) are below 2^122. Thus the shift
# and control errors, including comparison margins, fit in PAD,
# equivalent to 2^250 ticks.


def coefficients(x, y):
    # Scaled hF, hF' and h²J at π/4, 3π/4 and π.
    d = V*x-y/2
    alpha = d+y*A/2
    result = []
    for j, sin2, cos2 in [(1, 1, 0), (3, -1, 0), (4, 0, 1)]:
        u = j*A
        c2, s2 = Q(1+cos2, 2), Q(1-cos2, 2)
        f = -d*sin2-y*u*c2
        derivative = -2*d*cos2-y*c2+y*u*sin2
        j2 = d*d*s2-x*x*(3*u*sin2/8+c2*s2/4)+y*d*u*sin2+y*y*u*u*c2/2
        if j == 1:
            gamma = j2-alpha*derivative
        first = f+j*alpha*sin2
        second = j2-j*alpha*derivative-j*gamma*sin2-j*j*alpha*alpha*cos2
        if j == 1:
            assert first == second == 0
        else:
            result.extend((first, second))
    return result


def guards():
    n = 10**6
    M, Vmax = Q("1.001"), Q("1.05")
    h = Q("2.50001")/n
    assert Q(".785")+PAD < A < Q(".786")-PAD
    assert 0 < Q(3, 4)-1/PI < Q(".44")-PAD
    assert Q(".015")*(1+M) < Q(".05")*(1-Q(".015")/n**2)
    assert R*R/(8*n) < Q(1, 2)
    assert 1+Q("1.61")*h**2 < M and Vmax**2+Q(1, 2) < Q("1.61")
    assert h*h*((n/R)**2-Q("1.09")) > 1
    assert Q(".400001")**2*((n/R)**2-1) > (n/R**2)**2
    nr = Q("1.00001")
    assert n*h*Q(".400001") < nr and 1+nr/n < Q("1.2")
    assert R/(1+nr/n) > Q("2.4999") and n*h*nr < Q("2.5001")
    assert (V+4*M**3)/(1-6*M**2*h) < Q("5.3") < 27/(2*M*Q("2.5001"))
    assert 27*(1+Q(1, n))**2 < 28
    assert (A+PAD)*(2*M**3+3*M*M*h*Q("5.3")) < 2
    assert 4*M+2*Q("1.06")*V+Q(".4")*V < 8
    assert Vmax+4*h*M**3 < Q("1.06") and 4*(3*M**2*Q("1.06")+Q("2.4")) < 23
    g = Q(13, 8)
    assert M+1+Vmax*h+g*h*h < Q("2.01")
    assert 23*Q("2.01")+2*Vmax*g+g*g*h < 50
    t = Q(12, 5)
    assert t**3/6+Vmax*t*t/2+(Vmax**2+2*g)*t < 20
    assert 2*Q("1.06")*(M+1)+t+Q(".6")*M**2 < 8
    assert Vmax+t == Q("3.45") and 2*Vmax+3 == Q("5.1")
    assert 4*Vmax+6 == Q("10.2")
    assert Vmax**2+2*g+t*Vmax+t*t/2 < 10
    assert Vmax**2+2*(g+Q(9, 4))+Q("5.4")*Vmax+Q("4.32") < 19
    assert V-Q(".2")*(1-A-PAD) < Q("1.21")
    assert 10+Q("1.21")*Q("5.1") < 17 and 17*h < Q(".01")
    for j in [1, 3, 4]:
        r = Q("1.22")*j
        residual = 70+2*r**3/3+Q("86.7")*j+Q("5.1")*r*r+19*r
        if j == 1:
            assert residual < 200
        else:
            assert residual+(Q("41.14")+289*h)*j*j < 1400
    assert Q("3.45")*h+(Q("10.008")+70*h)*h**2 < Q(".00002")
    assert 1-Q(1, 5000)-8*h > Q(".99") and 8*h < Q(".001")
    assert Q(".05")/R**2 == Q(".008") and Q(".01")/R**3 == Q(".00064")
    assert Q(".99")*Q(".0086") > 200*h+Q(".008")
    assert Q(".008")+1400*h+M*Q(".03504") < Q(".05")
    assert 1400+800*M/Q(".99") < 2300 and (h*n)**2*(2300*h+Q(".001")) < Q(".05")
    # Compare all coefficients of two homogeneous quadratics by three evaluations.
    c3, c4 = [], []
    for x, y in ((Q(1), Q(0)), (Q(0), Q(1)), (Q(1), Q(1))):
        f3, p3, f4, p4 = coefficients(x, y)
        assert f3 == -2*V*x+(1-3*A)*y and f4 == -PI*y
        assert p3 == (2*V*V-Q(1, 4))*x*x+(6*A+1)*V*x*y+(6*A*A-3*A/2-1)*y*y
        assert p4 == -8*V*V*x*x+12*V*(1-A)*x*y+(4*A*A+8*A-4)*y*y
        c3.append(p3)
        c4.append(p4)
    for terms, bounds in [(c3, (10, 13, 13)), (c4, (Q("12.5"), 27, 9))]:
        u, w, both = terms
        v = both-u-w
        assert w > PAD and v > PAD and 0 < v*Q(".6")+w*Q(".36") < bounds[0]-u-PAD
        assert -bounds[0] <= u
        assert 2*abs(u)*M+v*Q(".601") < bounds[1]-PAD
        assert 2*w*Q(".601")+v*M < bounds[2]-PAD
    assert Q("10.05")+Q(".44")*Q("12.55") < Q("6.3")*2*V
    assert Q("12.55") < 4*(PI-PAD) and Q("6.3")*h < Q(".001")
    assert 13*Q("10.3")+Q(".44")*(27*Q("6.3")+36) < 91*2*V
    assert Q(".072")/(2*V)+91*h < Q(".0291")
    assert R*(Q(".0291")/(1-Q(".0291")*h)+Q("1.09")*h) < Q(".074")


def root(x):
    return Q(bisect(x*W*W//1, 2), W)


def down(x, scale=10**9):
    cell = (x-PAD)*scale//1
    assert cell == (x+PAD)*scale//1
    return cell


def test(n, c, b):
    sigma = Q(c, 10)
    h = 1/root((n/R)**2-1-sigma*sigma/4)
    f3, p3, f4, p4 = coefficients(h, h*sigma)
    e = b*h*h/1000
    y = (e-f4-p4)/PI
    x = (-f3-p3-e-(3*A-1)*y)/(2*V)
    _, v3, _, v4 = coefficients(x, y)
    hhat = x+(PI*v3-(3*A-1)*v4)/(2*V*PI)
    assert min(x, hhat) > Q(1, 10**18)
    shift, omit = R/hhat-n, R/x-n
    call = n+down(shift+Q(1, 2), 1)
    naive = n+down(omit+Q(1, 2), 1)
    assert abs(abs(shift)-Q(".0025")) > PAD and abs(shift) > PAD
    ok = abs(shift) < Q(".0025") and b*shift >= 0 and call == n and naive == n+c+6
    return (n, c, b, down(shift), down(omit), call, naive), ok


def control(n):
    f, g = root((n/R)**2-1), root(((n+1)/R)**2-1)
    rate = n*(2*n+1)/(R*R*(g+f)*f)
    h = 1/root((n/R)**2-Q(17, 16))
    scaled = n*h*rate/(1+rate/n)
    early = V*scaled
    cap = Q("10.6106")*scaled
    ok = True
    for x, lower, upper, rad in [(rate, Q(".99999"), Q("1.00001"), 0),
                                (early, Q("3.124"), Q("3.126"), 8*h*scaled),
                                (cap, 26, 27, 0)]:
        assert min(abs(x-lower-rad), abs(x-upper+rad)) > PAD
        ok &= lower+rad < x < upper-rad
    bits = 0
    while 2**bits < n**3*100:
        bits += 1
    ok &= (n != 10**6 or bits == 67) and (n != 10**18 or bits > 180)
    return (n, down(rate, 10**12), down(early, 10**12), -down(-cap, 10**12), bits), ok


def replay():
    tests, controls, misses = [], [], []
    for n in [1000000, 1346269, 102334155, 10**12, 10**18]:
        for c in range(4, 7):
            for b in range(-1, 2):
                row, ok = test(n, c, b)
                if not ok:
                    misses.append(row[:3])
                tests.append(row)
        row, ok = control(n)
        if not ok:
            misses.append((n, "control"))
        controls.append(row)
    return tests, controls, misses


def verify(name, header, expected):
    with (HERE/name).open("r", encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        saved = [tuple(map(int, row)) for row in rows]
    assert len(saved) == len(expected)
    for i, (a, b) in enumerate(zip(expected, saved), 1):
        assert a == b, (name, i, a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    guards()
    tests, controls, misses = replay()
    assert len(tests) == 45 and len(controls) == 5
    verify("tests.csv", "n c b shift omit call naive", tests)
    verify("controls.csv", "n rate early cap bits", controls)
    if options.details:
        print("Largest absolute shift in stored units", max(abs(t[3]) for t in tests))
        print("Uncorrected errors", sorted(set(r[-1]-r[0] for r in tests)))
        print("Clock bits", [r[-1] for r in controls])
        print("Forecast misses", misses)
    print("486 verified 45 recovered counts and five clock controls")
