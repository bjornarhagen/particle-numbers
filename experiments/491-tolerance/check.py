"""491. Replay with factored residual time and reciprocal exponentials."""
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
# ticks in π, root bisection <1 tick per frequency. The reciprocal
# h costs <1 tick since frequencies exceed 100. The largest inputs
# n are <2^41. Rationalizing kh−1 avoids cancellation and keeps
# the residual time bounded, with errors <2^24 ticks. On [−1,4]
# the Horner floors for exp(x) cost at most 144 exp(4)<2^14 plus
# a tail tick. The reciprocal has derivative less than 8 in magnitude
# on these ranges. Allow 2^40 ticks for all unscaled quantities.
# The factors n²<2^82, and bits tests use only powers of two
# through 2^50. The total error fits in PAD, i.e. 2^250 ticks.


def guards():
    assert Q("3.1415")+PAD < PI < Q("3.142")-PAD
    assert Q(".000388")+PAD < X < Q(".000389")-PAD
    # Small counts.
    x = Q(16, 47)
    M = 1+3*x/2
    assert Q(".583")**2 < x < Q(".5835")**2
    assert Q(".96")+Q(".48")**2*x < Q(17, 16)
    assert PI/2-PAD > Q(".69")+Q(".876")
    assert Q(".69")*(R-Q(".584")/2) > Q(".5")
    for n, h in ((6, Q(".462")), (7, Q(".385"))):
        assert h*h*((n/R)**2-Q(17, 16)) > 1
    assert Q(1, 16)+Q(".55")*(1+Q(".462")**2/16)+Q("1.321")**2/2 < Q("1.5")
    assert Q(".461")**2*6*Q(".55") > Q(".5")
    assert Q(17, 16)*T+PAD < Q("8.35")
    assert PI/2-PAD > Q("3.04")*Q(".385")+Q(".5")/R
    assert M-x*M*M/2 > Q("1.11") > Q(".8")*(1+Q("1.11")*x)
    assert M-Q(".571")*x*M*M/2 > Q("1.26")*(1+x/16)
    assert decay(Q("3.935"))**2+PAD < Q(".001")
    assert Q(".74925")/Q(".5835")-Q("1.001")*Q(9, 32) > Q(".79")/Q(".8")
    assert Q(".2515")*(PI+PAD) < Q(1, 4)+x*(Q("1.13")+Q(".79")*Q(".583"))
    assert Q("1.26")*(decay(Q(1, 8))-PAD) > Q("1.1")
    # Energy through the near return.
    h = Q(1, 100)
    assert h*h*((256/R)**2-Q(17, 16)) > 1
    assert (R+h*h*R*17/32) < Q("2.50014")
    M = 1+3*h*h/2
    assert Q(9, 16)+h*(M+3) < Q(".61")
    assert Q(9, 16)+h*(M+6+Q("4.5")*h*h) < Q(".64")
    assert 2*PI+(Q(17, 16)*T+Q(5, 4)+2*M)*h+PAD < Q("6.41")
    assert (X+PAD)/(1-Q(".0321")) < Q(".00041")
    assert Q(".00041")*Q("3.205") < Q(".0014")
    assert Q(65, 192)*h+Q(".61")+Q(".00105") < Q(".62")
    assert Q(".16")+Q(".0014")*Q(5, 16)+(Q(3, 32)+Q(".00041")*Q("1.505"))*h < Q(".17")
    assert Q("1.034")*(1-Q(".0321")) > 1
    assert Q("1.034")*(Q(".17")+Q(".31")*M) < 1
    # Final expansion and symmetric error budget.
    assert (T+PAD)*Q(289, 2048) < Q("1.2")
    D = 17*T/16-2+3*X/4
    assert (PI+PAD)+(D/2+PAD+Q("1.2")*h*h)*h < Q("3.18")
    z = Q("3.18")
    assert Q("1.034")*(z**3/6+Q(5, 4)*z)+Q(".012")+z*(z+PI+PAD)/2 < 20
    for i in range(-2, 2):
        d = R*R*(D/2-Q(5, 4)+5*X/16-(i*PI)**2/8)
        assert abs(d)+PAD < Q("3.02")*R**2 < 19
        if i == 0:
            assert d-PAD > 11
        if abs(i) == 1:
            assert Q("4.30")+PAD < d < Q("4.31")-PAD
    assert (PI+PAD)*Q(17, 32)+Q("3.02")*Q(17, 16)*h+21 < 24
    assert 24*Q("2.50014")**3 < 376
    assert Q("4.31")+Q(376, 256) < 6 and Q(376, 256) < Q("4.30")
    assert 19+Q(376, 256) < 128*(A-PAD)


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


def spectrum(n):
    h = 1/frequency(n)
    # exp(T−t*/2) via kh−1 = (17h²/16)/(1+kh).
    d = 17*h*h/(16*(1+n*h/R))
    y = T*d-(1-3*X/8)*h*h
    scale = 1+(Q(5, 4)-5*X/16)*h*h
    return {i: scale*decay(y+i*PI*h/2)-1 for i in range(-2, 2)}, h**3


def test(n, misses):
    w, r = spectrum(n)
    left = n*A-n*n*w[-1]
    # w stores W_i−1. The upper margin U_n is the drop below one.
    right = -n*n*w[1]-n*A
    radius = r*n*n
    for tag, x in (("left", left), ("right", right)):
        if not within(x, ("4.1", "4.5"), radius):
            misses.append((n, tag))
    values = []
    for correction in (0, Q("4.32")):
        target = (A-correction/n)/n
        assert w[0]+r+PAD < target < w[-2]-r-PAD
        assert abs(abs(left-correction)-radius) > PAD
        values.append(-1 if abs(left-correction) < radius else n-int(left > correction))
    candidate = n-1 if n < 1000 else -1 if n == 1000 else n
    if values != [n-1, candidate]:
        misses.append((n, values))
    return n, down(left), down(right), -down(-radius), *values


def control(n, a, misses):
    w, r = spectrum(a)
    j = 2*(n-a)
    target = A/a if n != a else -A/(2*a)
    above = a*(w[j]-target-r)
    below = a*(target-w[j+1]-r)
    assert min(abs(above), abs(below)) > PAD
    count = 2*n if min(above, below) > 0 else -1
    if a == n:
        ok = within(above, ("1.89", "2.04")) and within(below, ("1.89", "2.04"))
    else:
        ok = within(above, ("3.9", "4.03")) and within(a*below, ("4.1", "4.5"))
    limit = X*(A*a-6)/(a*a)
    bits = 1
    while Q(1, 2**bits) > limit:
        bits += 1
    assert Q(1, 2**bits)+PAD < limit < Q(2, 2**bits)-PAD
    if (not ok or count < 0 or (a == 256 and bits != 18)
            or (a == 10**12 and bits != 50)):
        misses.append((n, a, "control"))
    return n, a, down(above), down(below), count, bits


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
    counts = (256, 377, 610, 1000, 5000, 100003, 1000000, 1346269, 10**12)
    misses = []
    tests = [test(n, misses) for n in counts]
    controls = [control(n, a, misses) for n in counts for a in (n, n+1)]
    verify("tests.csv", "n left right radius edge trial", tests)
    verify("controls.csv", "n a above below count bits", controls)
    if options.details:
        print("Trial calls", [row[-1] for row in tests])
        print("Shared pairs", sum(t[-2] > 0 for t in controls)//2)
        print("Bits for smaller counts", [row[-1] for row in controls[::2]])
        print("Forecast misses", misses)
    print("491 verified nine tolerance and 18 ambiguity certificates")
