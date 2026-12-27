"""494. Replay with scaled interpolation and rationalized delay."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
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


def decay(x):
    assert -1 < x < 4 and factorial(145) > W*4**145*55
    y = x*W//1
    total = W
    for j in range(144, 0, -1):
        total = W+y*total//(j*W)
    return Q(W, total)


PI = Q(4*(atan(2)+atan(3)), W)
R = Q(5, 2)
T = PI*R
A = T/2
X = decay(T/4)**4


# Error in ticks of 1/W. The arctangent floors and tails cost <2^12
# ticks in π, bisection <1 tick per frequency. Inverse frequencies
# cost <1 tick as every frequency exceeds 1.7. Evaluating kh with
# the largest k can cost <2^41 ticks, hence rationalizing the delay
# costs <2^50. Horner floors and truncation cost <2^15 ticks extra,
# and the reciprocal in decay amplifies by <8 on these arguments.
# Allow 2^64 ticks on unscaled values and 2^110 ticks after the
# factor n+1. PAD is 2^250 ticks. Use exact rational arithmetic
# on floors of quantities that may land on a cell boundary.


def guards():
    assert Q("3.1415")+PAD < PI < Q("3.142")-PAD
    assert Q(".000388")+PAD < X < Q(".000389")-PAD
    assert Q(".584") > 1/frequency(5)+PAD
    assert decay(PI*Q(".584")*(1+Q(".584")*R*Q(17, 16))/2)-PAD > Q(".09")
    assert min(Q(".09")-Q(1, 16), Q(1, 64)) > max(Q(1, 100), A/256+PAD)
    # Signs controlling J and the inserted knots of the alternative response.
    center = R**2*(17*T/32-Q(9, 4)+11*X/16)
    assert 11+PAD < center < 19-PAD
    assert abs(center-(R*PI)**2/2)+PAD < 19
    assert Q("4.30")+PAD < center-(R*PI)**2/8 < Q("4.31")-PAD
    assert Q(376, 256) < min(Q("4.30"), 6-Q("4.31"), 128*A-19-PAD)
    # Upper envelope for lower-level shifts and m's clock cost.
    assert decay(3)**4+PAD < X/32
    assert 10**6/frequency(10**6)+PAD < Q("2.50001")
    v = Q("12.00012")
    assert (v+47*Q("2.50001")**2/10**6)*1000001 < 16*(10**6-v)
    assert 1+Q("2.01")/R < Q("1.81") < 4


def frequency(n):
    return Q(bisect((64*n*n-425)*W**2, 2), 20*W)


def down(x, scale=10**12):
    k = (x-PAD)*scale//1
    assert (x+PAD)*scale//1 == k
    return k


def within(x, limits, radius=0):
    a, b = Q(limits[0])+radius, Q(limits[1])-radius
    assert abs(x-a) > PAD and abs(x-b) > PAD
    return a < x < b


def test(n, H, misses):
    m = n+1
    # Use units of X/(32m) throughout. The three knots below b
    # are (8/(1+H),m−8), (m,m), and (32m−8,m+8).
    assert 0 < 8 < m-8 < m < m+8 < 16*m < 32*m-8
    bend = Q(15*m, 4*(31*m-8))
    slope = (m-8)*(1+H)//8
    if not (Q(".1209") < bend < Q(".1211") and 25*slope > 3*m*(1+H)):
        misses.append((n, H, "map"))
    # Compare X on either side of two consecutive dyadic cutoffs.
    numerator = 4*m*m*H
    bits = (numerator*X.denominator//X.numerator).bit_length()
    assert Q(numerator, 2**bits)+PAD < X < Q(2*numerator, 2**bits)-PAD
    if bits != {(10**6, 1): 54, (10**12, 10**9): 123}.get((n, H), bits):
        misses.append((n, H, "rate"))
    return n, H, n+n-1, bend*10**12//1, slope, bits


def control(n, misses):
    h = 1/frequency(n)
    delay = T*17*h*h/(16*(1+n*h/R))+PI*h/2
    if n >= 256:
        size = (n*A-6)/(n*n)
        margin = Q(169*n-37600, 100*n*n)
    else:
        size = Q(1, 20*n)
        margin = Q(9, 20)
    reach = decay(delay)-size-Q(1, 16)
    split = Q(1, 32)-2*size
    if not within(split, (0, ".001" if n == 256 else 1)) or margin <= 0:
        misses.append((n, "separation"))
    limits = (".03", ".05") if n == 5 else (".90" if n >= 256 else 0, 1)
    if not within(reach, limits):
        misses.append((n, "gate"))
    cells = [-1, -1]
    if n >= 1000000:
        factor = decay(-Q("12.00012")/n)
        s = (factor-1+factor*47*h**2)*(n+1)/32
        if not (within(s, (".37", ".38")) and within(2*s, (".74", ".76"))):
            misses.append((n, "displacement"))
        cells = [-down(-s), -down(-2*s)]
    sep = down(split) if n >= 256 else split*10**12//1
    return n, sep, down(reach), margin*10**12//1, *cells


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
    cases = [1000000, 1000003, 1346269, 1000000000000]
    misses = []
    tests = [test(n, H, misses) for n in cases for H in (1, 1000, 1000000000)]
    controls = [control(n, misses) for n in [5, 6, 7, 8, 34, 255, 256, 610]+cases]
    verify("tests.csv", "n H J bend stretch bits", tests)
    verify("controls.csv", "n split reach margin a_shift g_shift", controls)
    if options.details:
        print("Rate bits", [r[-1] for r in tests])
        print("Smallest guard margins in stored units",
              [min(row[i] for row in controls) for i in range(1, 4)])
        print("First displacement bound pair", controls[-4][-2:])
        print("Forecast misses", len(misses), misses)
    print("494 verified 12 finite prefixes and 12 guard calculations")
