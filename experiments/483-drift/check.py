"""483. Verify both tables by rationalized frequencies and phase drift."""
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
    assert 0 < x < 2 and factorial(145) > W*2**148
    y = x*W//1
    total = W
    for j in range(144, 0, -1):
        total = W+y*total//(j*W)
    return Q(W, total)


PI = Q(4*(atan(2)+atan(3)), W)
EM = decay(1)


# All algebra apart from indicated series and root floors is exact.
# Errors in ticks of 1/W. Arctangent tails and floors cost <2^12
# ticks in π. Frequencies cost <1 tick. Taking reciprocals contracts
# (the frequencies exceed 10^5) and rationalized differences cost
# <4 ticks. Multiples in the phase and timing computations are <2^42.
# Products of these by π, and the rate and two times, cost <2^64
# ticks. Phase drift uses only the bounded frequency difference
# and a clock adjustment with coefficient <=1. Allow 2^72 ticks
# there. Floors in each power recurrence and the tails cost at most
# 2*145²+1. Taking exp(−x) on the positive real axis and sine do
# not amplify argument errors. The largest remaining factors are
# n²<2^80, and the only small denominator used for division after
# forming q,h is the clock ratio >.99. Allowing 2^180 ticks covers
# all products and scaled results. PAD gives 2^250 ticks.


def guards():
    n = 10**6
    m, a = Q(1001, 1000), Q("2.50001")
    q = a/n
    f2 = Q(4, 25)-Q(17, 16*n*n)
    assert a*a*f2 > 1 and Q(".400001")**2*f2 > Q(4, 25)**2
    assert Q(5*n, 2*n+2) > Q("2.49999") and a*a*Q(".400001") < Q("2.50003")
    assert Q(n, n+1) > Q(".999998") and Q(".400001")*a < Q("1.00001")
    assert Q("3.1415")+PAD < PI < Q("3.1416")-PAD
    assert 1+3*q*q/2 < m*m and 1+2*m**3 < Q("3.01") < 8/a
    assert (1+m)*Q("3.01") < Q("6.03") < 16/a
    assert 2+4*(EM+PAD)**2 < Q("2.55")
    assert 1+Q("2.55")*m**3 < Q("3.56")*(1-6*m*m*q)
    assert 2*m*Q("3.56")*Q("2.50003") < 18
    assert Q("1.00001")*(1+3*q*q/2)*(EM+PAD)/Q(".999998")+Q(18, n) < Q(".368")
    assert 2*m**3+3*m*m*Q("3.6")*q < Q("2.5")
    assert 8*m+Q("6.02") < 15 and 1+15*q < Q("1.25")
    assert Q(".8")*m < 1 and Q(".8")*Q("6.03") < 5
    assert Q("2.49999")*(1+(PI-PAD)/16-22*q) > Q("2.99")
    assert Q("2.50003")*(Q("1.8")+22*q) < Q("4.51")
    # Fast zeros, peak estimates, offsets and the nearby-frequency case.
    assert 6*m*m*Q("3.01") < Q("18.75") and 81*a*a < 520
    assert Q(".368")*39*q*q < Q(1, n)
    assert decay(Q(313, 200))-PAD > Q(1, 5)
    assert (PI+PAD)*a/Q(".99") < 8
    assert 3-Q(16, n) > Q(".8")
    assert Q(wave(W//50)[1], W)-PAD > Q(".019")
    assert (Q(".019")-Q(8, n))**2 > 5*(Q(".00006")+Q(8, n)**2)
    assert Q(8, n)*Q("1.01") < Q(".001")
    assert decay(Q(101, 2000))-PAD > Q(".95")
    assert Q(".475")*(1-8*Q(".02")) > Q(".368")+Q(260, n)
    assert (Q(".99")*Q(".8")-Q(".05"))*Q("2.5") == Q("1.855")
    assert Q("1.855")*(3-Q(8, n)) > Q("5.56")
    assert Q(".456") > Q(".368")+Q(260, n)
    assert a*(Q(".05")+Q("1.01")*Q(".400001")) < Q("1.15")
    assert 1+3*Q("1.15") < Q("4.5") and Q(".400001")/10+Q(".55") < Q(".6")
    assert 5*(Q(".368")+Q("2.25")*m*m) < 18
    assert 1-Q(".6")**2/6 == Q(".94") and Q(".94")*54 > 50 and Q(".05")*4 < 1
    assert (EM-PAD)*(1-Q("2.5")/n)*(1-Q("72.75")/n)-Q(260, n) > Q(".367")


def fib(j):
    if j == 0:
        return 0, 1
    u, v = fib(j//2)
    a, b = u*(2*v-u), v*v+u*u
    return (b, a+b) if j%2 else (a, b)


def cases():
    for j in range(31, 41):
        n, other = fib(j)
        assert other > n+1 and n >= 10**6
        yield n
    p = 1000003
    marks = bytearray(p+2)
    for i in range(2, 1001):
        if not marks[i]:
            for j in range(i*i, p+2, i):
                marks[j] = 1
    assert not marks[p] and marks[p+1] and 1001**2 > p+1
    yield p
    yield 10**12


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


def replay():
    tests, controls, misses = [], [], []
    for n in cases():
        f, g = frequency(n), frequency(n+1)
        diff = Q(4*(2*n+1), 25)/(f+g)
        rate = n*diff/g
        inside = n*n*diff/(f*g)
        early = inside*(16+PI)/16
        j = down(2*f/PI, 1)
        late = n*(decay(PI*j/(2*g))-decay(PI*j/(2*f)))
        cap = n*diff/f*(1+3/(2*f*f))*EM+Q(18, n)
        tests.append((n, j, down(rate), down(inside), down(early), down(late), -down(-cap)))
        errors = (0, 15*inside/f, 22*inside/f, Q(19, n), 0)
        limits = ((".999998", "1.00001"), ("2.499", "2.501"), ("2.990", "2.992"),
                  (".3678", ".3679"), (".36787", ".368"))
        for i, (value, bounds, radius) in enumerate(zip(
                (rate, inside, early, late, cap), limits, errors)):
            if not within(value, bounds, radius):
                misses.append((n, i))
        t = PI*(n//4)/f
        for b in [0, 1, 3, 4]:
            # The small wave has cos²=1/2, the other (1−sin(2 drift))/2.
            drift = (diff-b*g/(2*n))*t
            s = Q(wave(2*drift*W//1)[1], W)
            first = (t+PI/(4*f))/2
            other = t*(2*n-b)/(4*n)+PI/(8*g)
            gap = (decay(first)-decay(other)*(1-s))/2
            controls.append((n, b, down(t), down(gap)))
            size = (".187", ".188") if abs(2-b) == 2 else (".132", ".133")
            if not within(t, ("1.96", "1.97")):
                misses.append((n, b, "time"))
            if not within(gap if b < 2 else -gap, size, Q(32, n)):
                misses.append((n, b, "gap"))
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
    assert len(tests) == 12 and len(controls) == 48
    verify("tests.csv", "n l rate inside early late cap", tests)
    verify("controls.csv", "n b time gap", controls)
    if options.details:
        print("Minimum late center and maximum cap", min(r[-2] for r in tests),
              max(r[-1] for r in tests), "in units of 10^-12")
        print("Gap signs", [1 if r[-1] > 0 else -1 for r in controls[:4]])
        print("Forecast misses", misses)
    print("483 verified 12 aligned and 48 offset comparisons")
