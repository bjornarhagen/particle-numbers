"""Independently verify 478 by angle addition and expanded harmonics."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**260


def atan(d):
    power, out = d, 0
    for i in range(220):
        out += W//((2*i+1)*power)
        power *= -d*d
    assert power > W
    return out


def wave(x):
    assert abs(x) < 2*W and factorial(145) > W*2**145
    v = W
    c, s = 0, 0
    for j in range(145):
        if j % 2:
            s += v*(-1)**(j//2)
        else:
            c += v*(-1)**(j//2)
        v = v*x//(W*(j+1))
    return c, s


def decay(x):
    # Return exp(−x) by taking the reciprocal of a positive series.
    assert 0 < x < W//100 and factorial(145) > 3*W
    total = W
    for j in range(144, 0, -1):
        total = W+x*total//(j*W)
    return W*W//total


PI = 4*(atan(2)+atan(3))
FREQ = Q(2, 5)
SLOPES = (Q(0), Q(26, 125), -Q(26, 125), -Q(3, 25), -Q(11, 80))


# Tick error accounting for all rows, including the uncorrected controls.
# The arctangents and π cost less than 2^12 ticks with the tails.
# Nominal time, time with jitter, decay factors and c,B cost <2^30
# using the nonexpanding ratios in time, 144 Horner steps with ratios
# <.01, a tail <1 tick and a contracting reciprocal. A(t)>.99.
# The wave terms cost at most 2*145^2 ticks from floors, plus one for
# the tail and the argument error by the mean value theorem. Reduced
# carrier and ripple angles use factors no larger than one after exact
# rational simplification. Allow 2^40 ticks for their sine and cosine
# and 2^54 ticks after addition, doubling twice and forming the slope sum.
# All trigonometric values have magnitude <=1 before errors.
#
# In the harmonic expression k<2^40 and k²<2^80 multiply at most
# 2^54 ticks with bounded factors (<8). The error of D2 is <2^150
# including additions. b²/k²<7, so expressing D2 in the reported score
# costs <2^156 ticks, including error on the ratio of decays (itself
# <2^35 ticks). The added offset uses b²<2^80. The final score, the
# allowance and the simple target together cost less than PAD ticks.


def constants():
    lower, upper = Q(31415, 10000), Q(31416, 10000)
    assert lower*W+PAD < PI < upper*W-PAD
    n = 10**6
    inv = 1/(FREQ*n)
    duration = Q(1, 125000)
    assert upper*inv < duration and lower*FREQ*n > 2
    assert FREQ**2/100 == Q(1, 625)
    assert (13+64*duration)/(1-3*duration**2/2) < Q(1301, 100)
    assert Q(9, 4)*Q(1401, 100)+4+4*inv < 40
    M = Q(500001, 500000)
    assert 5*duration/32 < M-1 and 17*duration/32 < Q(1, 100000)
    assert M+Q(5, 4)+40*inv < Q(8, 5)**2
    j = Q(1001, 1000)
    assert M+9*inv*inv+Q(83, 2)*inv < j
    assert j*(1-duration/2) > 1 and 1+j*inv*inv < j
    assert 2*j+j*j < 4
    limit = Q(19, 10)
    assert Q(99, 50)*(FREQ*limit)**2 > j
    assert upper/4 < Q(393, 500)
    assert min(FREQ*lower*a-Q(626, 625)*ratio-Q(393, 500)
               for a, ratio in ((2, 1+Q(2, n)), (3, limit))) > Q(7, 10)
    assert duration < lower/250 and Q(99, 1000)*lower > Q(1, 100)
    assert 1-Q(1, 60000) > Q(69, 70) and 1-Q(1, 60000) > Q(9, 10)
    assert (1-Q(1, 100000))*(1-Q(1, 20000)) > Q(99, 100)
    assert Q(9, 1000)/inv-1 > Q(8, 5)
    # Last two trials with t and the physical sensor errors.
    e = Q(1, n)
    y2 = 1+2*e+e*e
    z = upper*FREQ*e+2*e+e*e+y2/625
    z += (upper*e+(1+e)*(inv+FREQ*e/100))/4+duration*(1+e)*upper/8
    assert z < Q(81, 50000)
    q = upper*(FREQ+Q(1, 4))
    L = Q(31, 10)
    assert q+1+z < L and q*q-1 < 4
    assert Q(163, 100000)+(L+3)*L**2*inv**2/6 < Q(17, 10000)
    assert (2*q+Q(17, 10000))*17 < 70
    assert M-1+(M+Q(5, 4))*(L*inv)**2+(40+L/2)*inv < Q(1, 5000)
    assert 1-1/y2 < 3*e
    assert Q(72, 10000)+12*e < Q(6, 100)*FREQ**2
    assert (upper/4)**2 + Q(208, 100)*FREQ**2 < 1
    assert (lower*(FREQ-Q(13, 100)))**2 + Q(192, 100)*FREQ**2 > 1
    assert Q(8108, 10**6)+Q(10001, 100)/(2*n) < Q(1, 100)
    assert (Q(1, 100)+Q(57, 2*n)) < Q(19, 1000)*FREQ*Q(135, 100)
    assert Q(19, 1000)+Q(185, 1000)/FREQ < Q(1, 2)
    for d in map(abs, SLOPES):
        v = 2*FREQ
        assert d <= Q(1, 4)
        assert d**4+(v*d)**2 < Q(1, 16)
        assert (3*v*d*d)**2+(d*v*v+d**3)**2 < Q(1, 16)
        assert (d**4+4*d*d*v*v)**2+(v**3*d+6*v*d**3)**2 < Q(1, 16)


def down(value):
    a = (value-PAD)*10**9//W
    assert a == (value+PAD)*10**9//W
    return a


def score(n, slope, stress, a, correction):
    b = n-a
    k = n*FREQ
    nominal = PI//(FREQ*b) - (W//(FREQ*b)**2 if correction else 0)
    jitter = Q(stress, 100*b*b)
    actual = nominal + (jitter*W//1)
    assert PAD < actual < W//125000-PAD
    A, E = decay(actual//2), decay(nominal//2)
    B = W+5*(W-A)//16
    c = -W+17*actual//32-3*(W-A)//4
    # Work modulo π and evaluate the two incoming angles separately.
    residual = a*PI//b + (k*jitter*W//1)
    if correction:
        residual -= n*W//(FREQ*b*b)
    cx, sx = wave(residual)
    ch, sh = wave(actual*4//5)
    S = 2*slope*ch//1
    cd, sd = wave(sh*slope//(2*FREQ))
    cs, sn = (cx*cd-sx*sd)//W, (cx*sd+sx*cd)//W
    c2, s2 = (cs*cs-sn*sn)//W, 2*sn*cs//W
    c4 = (c2*c2-s2*s2)//W
    # D2 in double angles, using exact k and retaining the sign of sin(2z).
    D2 = B*(W+c2)//(2*W) - k*k*(W-c2)//2
    D2 += (k*c-c*S//(2*W))*s2//W - c*c*c2//W**2 - A*(W-c4)//(32*W)
    offset = (A-E)*W*b*b//E - stress*W*W//(100*E)
    values = []
    for sign in (-1, 1):
        endpoint = offset + (D2+sign*40*W/k)*A*b*b//(E*k*k)
        if correction:
            x = a*FREQ+slope
            limit = (W-PI*PI*x*x//W)//FREQ**2
            assert abs(endpoint-limit)+PAD < Q(2, 25)*W
        assert abs(endpoint-2*W) > PAD
        values.append(endpoint)
    lo, hi = values
    assert lo+2*PAD < hi
    return down(lo), -down(-hi), (1 if 2*W < lo else 0 if hi < 2*W else -1)


def replay():
    tests, controls, misses = [], [], []
    for n in (1000001, 2*10**6, 14930352, 1000000000, 1000000000000):
        bits = 0
        while 2**bits < (2*n)**2*250:
            bits += 1
        if n == 10**12 and bits <= 88:
            misses.append((n, "bits", bits))
        for p, d in enumerate(SLOPES):
            for stress in range(-1, 2):
                lo, hi, own = score(n, d, stress, 0, True)
                left, right, early = score(n, d, stress, 1, True)
                first = {1: n-1, -1: -1, 0: n if own == 1 else -1}[early]
                wanted = n-int(p == 2 or (p == 4 and stress == -1))
                if (n, p, stress) == (1000001, 4, 0):
                    wanted = -1
                if first != wanted or own != 1:
                    misses.append((n, p, stress, early, own))
                tests.append((n, p, stress, left, right, lo, hi, first))
            low, high, hit = score(n, d, 0, 0, False)
            if hit != int(d < 0):
                misses.append((n, p, hit))
            controls.append((n, p, low, high, hit, n+4-1000000, bits))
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
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 75 and len(controls) == 25
    verify("tests.csv", "n p s early_low early_high own_low own_high first", tests)
    verify("controls.csv", "n p low high trigger shots bits", controls)
    if options.details:
        print("First early", sum(r[-1] == r[0]-1 for r in tests))
        print("Unresolved", [r[:3] for r in tests if r[-1] == -1])
        print("Uncorrected hits", sum(r[4] for r in controls))
        print("Sufficient clock bits", [r[-1] for r in controls[::5]])
        print("Forecast misses", misses)
    print("478 verified 75 last-two-trial bounds and 25 uncorrected controls")
