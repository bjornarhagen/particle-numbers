"""489. Independent peak replay by factoring out the slow envelope."""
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
    assert 0 < x < 4 and factorial(145) > W*4**145*55
    y = x*W//1
    total = W
    for j in range(144, 0, -1):
        total = W+y*total//(j*W)
    return Q(W, total)


PI = Q(4*(atan(2)+atan(3)), W)
EM = decay(1)


# Errors in ticks of 1/W. The two arctangents cost under 2^12
# ticks in π. Root bisection costs <1 tick in each frequency, and
# the reciprocals are contractions. Rationalized δ uses a sum of
# frequencies >10^5 in the denominator. Allow 2^16 ticks for δ.
# Multiplication by n² costs <2^80. The remaining arguments of
# exponentials (including multiples of q,h and δ) and index floor
# cost <2^105 ticks. The exponential Horner steps have multipliers
# <=4/j. Thus all 144 floors cost <144 exp(4)<2^14 ticks, plus one
# for the tail. Taking the reciprocal contracts on [1,∞).
# The inverse decay used for the very late ratio is below 55.
# Its derivative factor with respect to decay is below 55². All
# remaining factors are bounded by 512 except the scale n<2^40
# on gaps. Allow 2^180 ticks in total. PAD covers 2^250 ticks.


def guards():
    n, a, M = 10**6, Q("2.50001"), Q("1.001")
    q = a/n
    assert Q("3.1415")+PAD < PI < Q("3.1416")-PAD
    assert (Q(4, 25)-Q(17, 16*n*n))*a*a > 1
    assert 1+3*q*q/2 < M*M and M**4 < Q(3, 2)
    assert 1+2*M**3 < Q("3.01")
    assert Q("3.01")+M/4+Q(32, 3)*q*q < 4 and Q("3.01")*q < 1-8*q*q
    assert (1+4*q*q)*(1-2*q*q) > 1+3*q*q/2 and 16*q < PI-PAD
    assert 1+Q("2.55")*M**3 < Q("3.6")*(1-6*M*M*q)
    assert 2*M**3+Q("10.8")*M*M*q < Q("2.1")
    assert PI-PAD-4*q > 3 and (1-8*q*q-Q("3.01")*q)**2 > Q(".99")
    assert 4*M*(4+Q("6.3"))*q < 3*Q(".99")
    assert Q(".999998")*(2-Q(8, n)) > Q("1.99")
    assert decay(Q(199, 200))+PAD < Q(2, 5)
    assert 43*Q(2, 5)*a*a < 260 and (1-39*q*q)*(EM-PAD) > Q(".3")
    assert (EM-PAD)*Q(".999998")*(1-Q(4, n))-Q(260, n) > Q(".367")
    assert (PI+PAD)/2+4*q < Q("1.6")
    assert ((PI+PAD)/2+4*q)*a < 4
    assert (2+q/2)*M*M < Q("2.01")
    assert (Q(".367")-Q("4.51")/n)*Q(5*n, 2*n+2)/Q("2.01") > Q(".45")
    assert (1+44*q*q)*(1-39*q*q) > 1+4*q*q
    assert (PI+PAD)/2+44*q < 2
    assert Q("1.00001") < Q("1.25") and (1+2*q*q)*(1-q*q) > 1
    assert (1+44*q*q)*(1+2*q*q) < 1+47*q*q
    assert (PI+PAD)/2+8*q < 2
    assert M*M/(1-q) < Q(50, 47)
    assert Q(".25")/Q(".999998") < Q(".5")
    assert Q("1.23")**2 > Q("1.5")
    assert (Q("3.01")**2+Q("4.24")**2)*(PI+PAD)**2 < 4*81
    assert 50*(PI+PAD)**2 < 4*(47-16-18-Q(".5"))**2
    assert (PI+PAD)**2/2 < Q("2.3")**2 < Q(23*23, 70)
    assert a*a*70 < 440
    assert PI+PAD+4*q < 4 and Q("24.8")*M < 25
    assert Q("3.01")*(1+M)+16*q < 7
    assert Q("3.36")*q+8*q*q < 1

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
        delta = Q(4*(2*n+1), 25)/((f+g)*f*g)
        idx = down(2*f/PI, 1)
        assert delta*n*n < Q("2.50003")-PAD
        first = PI*n*n*delta/2
        limits = [("3.926", "3.928"), (".367", ".369"), (".270", ".271"),
                  (".077", ".078")]
        for i, bounds in zip([1, idx, 2*idx, n], limits):
            if i == 1:
                value, radius = first, 50*n*n*delta/f
            else:
                em = decay(i*PI/(2*g))
                assert em+PAD < Q(".4")
                value = n*em*(1-decay(i*PI*delta/2))
                radius = Q(260, n)
            if not within(value, bounds, radius):
                misses.append((n, i, "gap"))
            tests.append((n, i, down(value), down(value-radius), -down(-value-radius)))
            if i == idx:
                clock = (n*value-Q("264.51"))/(g*Q("2.01"))
        ratio = 1/decay(first)
        zero = n**4*delta**2
        lo = zero*(1-Q("3.36")/f-8/f**2)**2*(1-Q(".8")/g)
        hi = zero*(1+Q("3.36")/f)**2
        if not within(ratio, (50, 51), 44*ratio/f**2):
            misses.append((n, "ratio"))
        if not within(clock, (".45", ".46")):
            misses.append((n, "clock"))
        for v in (lo, hi):
            if not within(v, ("6.249", "6.251")):
                misses.append((n, "zero"))
        controls.append((n, down(ratio), down(clock), down(zero)))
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
    assert len(tests) == 48 and len(controls) == 12
    verify("tests.csv", "n i center low high", tests)
    verify("controls.csv", "n ratio clock zero", controls)
    if options.details:
        print("Smallest certified scaled near-two gap", min(r[3] for r in tests[1::4]),
              "in units of 10^-12")
        print("Smallest scaled clock lower bound", min(r[2] for r in controls),
              "in units of 10^-12")
        print("Forecast misses", misses)
    print("489 verified 48 ordered peak comparisons and 12 controls")
