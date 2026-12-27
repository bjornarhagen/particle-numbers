"""Independent verification of 468 from real quadratic forms and bisection."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**290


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


def decay(gamma):
    x = 5*gamma//4
    assert 0 < x < 2*W and factorial(145) > W*2**146
    total = W
    for j in range(144, 0, -1):
        total = W+x*total//(j*W)
    return W*W//total


PI = 4*(atan(2)+atan(3))
BETA = (bisect(5*W**2, 2)-W)//2
GAMMA = PI*(W-BETA)//W
A = decay(GAMMA)
B = W+5*(W-A)//16
C = 85*GAMMA//64-W-3*(W-A)//4
SQ5 = bisect(5*W*W, 2)
CG, SG = wave(GAMMA)


# Errors in ticks 1/W. Alternating remainders plus 220 floors cost
# <221 per arctangent. π and γ cost <2^12. Integer roots and β cost
# <2 ticks. All signed powers through j=40 cost <150 by contraction.
# The recurrence for the exponential has multipliers ≤2/j. Its
# floors cost <300, the tail <1 and input error costs at most eight
# times the argument error. Reciprocal contracts. All constants
# and the reduced angles therefore cost <2^20.
#
# wave costs <2*145² ticks in floors and <1 in tail in addition to
# argument error. The azimuth table below uses <20 unit rotations,
# and sine addition for z costs <2^30 ticks per component. All
# brightness terms are bounded with slopes <.1 and inverses 1/k<1.
# Allow 2^40 for loss. The polynomial has derivative ≤1.06 and
# contracting Horner steps on the gate with <32 coefficients.
# Rescaling each by k²<2^54 gives error <2^100. The score is
# sqrt(3)-Lipschitz by the proof. In evaluating its real quadratic
# form at rounded values the only inexact coefficient is √5 of
# error <1 tick. Even bounding each input by 2^54, this costs
# <2^116 ticks before the last square root. Taking the square root
# of that absolute error allows 2^258 ticks including at zero.
#
# The rectangle constants cost <2^60 ticks from k<2^27. Bisection
# uses fixed integer a,b,H from these constants and exact polynomial
# signs. Over the searched x intervals the derivative of the scalar
# equation in absolute value is >1 after substitution, and b>1.
# The perturbation in a,b,H costs <2^70 ticks in the result. PAD
# is used to check signs and rounding only.


def constants():
    assert Q(".222")*W < A-PAD and A+PAD < Q(".224")*W
    assert Q("1.242")*W < B-PAD and B+PAD < Q("1.244")*W
    assert PAD < C < W//64-PAD
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert Q(".9")*W < SG-PAD and CG+PAD < Q(".4")*W and CG > PAD
    assert Q(".4")/(5*Q(".9")) < Q(".1")
    c = Q(1, 64)
    k = 400000
    assert Q(".566")+c < Q(".582") and Q("2.2")-c > Q("2.18")
    assert Q("1.244")+Q(".014")+c/20 < Q("1.262")
    assert Q(81001, k) <= Q(".20251")
    assert (Q(".25")+Q(".582")/k)**2+Q("1.5")/k**2 < Q(".063")
    assert Q(".07")+Q("1.5")/k**2 < Q(".071") < Q(".072")-c/k
    assert Q("3.142")/2+Q(".25")+c/k < Q("1.83") < Q("3.14")-Q(".27")
    assert (Q(".27")*(1-Q(".27")**2/6))**2 > Q(".071")
    assert Q("1.3")*Q(".072")+c/20 < Q(".095")
    assert (1-Q(".929")**2)/(3*Q(".929")**2) < Q(".06")
    assert Q("1.06")*Q(".31751")+Q(".02")+Q(".06")*Q("1.244") < Q(".44")
    assert Q("1.733")**2 > 3 and Q(".763")**2 > 3*Q(".44")**2
    assert Q(".582")**2+Q(".763")+Q(".14") < Q("1.242")
    assert Q("2.18")**2 > Q("1.244")+Q(".763")+Q("2.74")
    assert Q("2.236")**2 < 5 < Q("2.24")**2
    assert Q("3.14")*2/(5*Q("2.245")) > Q(".55")
    assert Q("3.142")*2/(5*Q("2.231")) < Q(".566")
    assert 4*Q(".566")+2*Q("1.2") < 5
    assert Q(".566")+Q("2.35") < 5
    assert 3/(k*Q(".9")) < Q(".25")
    assert (5+c)*(Q(125, 3)+25*c)/k+Q(33, k)+Q(5, 128) < 1
    assert 25*(Q("1.3")+c**2) < 33 and Q(9, 8)*81001/k < Q(".228")
    for a in (Q(".534"), Q(".582")):
        for b in (Q("1.092"), Q("1.14")):
            for h in (Q("1.78"), Q("1.95")):
                assert Q("1.78") < 3*Q("1.242")/4+b*b-a*a
                assert 3*Q("1.244")/4+b*b-a*a < Q("1.95")
                for size in (3, 4):
                    assert min(edges(size, a, b, h, Q(".228"))) > 0
    assert Q(".534") < Q(".55")-c and Q(".566")+c < Q(".582")
    assert Q("1.092") < Q("1.1")-c/2 and Q("1.132")+c/2 < Q("1.14")


def edges(size, a, b, h, err):
    def scores(x, y):
        def diff(t):
            return h-t*t*(x*x-y*y)-2*t*(a*x-b*y)
        if size == 3:
            l, r = diff(-1), diff(Q(1, 2))
            return (l+2*r)/3, (l-4*r)/6
        l, r = diff(1), diff(-1)
        return (l+r)/2, (r-l)/4
    if size == 3:
        left, right, bottom, top = map(Q, ["1.5", "2.35", "-.5", ".8"])
        smallest = Q(0)
        radius = err*5/6
    else:
        left, right, bottom, top = map(Q, ["1.2", "2", ".4", "1.2"])
        smallest = bottom
        radius = err/2
    return [scores(left, smallest)[0]-err, -scores(right, top)[0]-err,
            scores(left, bottom)[1]-radius, -scores(right, top)[1]-radius]


def floor(x):
    lower = (x-PAD)*10**9//W
    assert lower == (x+PAD)*10**9//W
    return lower


def center(p, n, size):
    a, b = abs(p-C), abs(2*p-C//2)
    h = 3*B//4+(b*b-a*a)//W
    assert Q("1.78")*W < h-PAD and h+PAD < Q("1.95")*W
    slack = min(edges(size, Q(a, W), Q(b, W), Q(h, W), Q(9*81001*5, 16*n)))*W//1
    assert slack > PAD
    if size == 3:
        offset, factor = h*W//2, 2
        left, right = 3*W//2, 47*W//20
    else:
        offset, factor = 0, 1
        left, right = 6*W//5, 2*W

    def sign(x):
        return (factor*h*W-x*x)*b*b+(a*x-offset)**2

    assert sign(left) > 0 and sign(right) < 0
    while right-left > 1:
        x = (right+left)//2
        if sign(x) > 0:
            left = x
        else:
            right = x
    y = (a*left-offset)//b
    assert -W//2+PAD < y < 6*W//5-PAD
    if size == 3:
        assert y < Q(".8")*W-PAD
    else:
        assert y > Q(".4")*W+PAD
    return left, y, slack


def circle():
    c, s = wave(PI//10)
    x, y = W, 0
    for _ in range(20):
        yield x
        x, y = (x*c-y*s)//W, (x*s+y*c)//W


ANGLES = list(circle())


def deficits(q, n, h, l):
    cq, sq = wave(q)
    for i in range(5):
        u = ANGLES[l+4*i]//(1 << h) if h else 0
        cr, sr = wave(u*SG//W)
        slopes = 4*u*CG//(5*W)
        w = (cr*cq-sr*sq)//W
        s = (sr*cq+cr*sq)//W
        t = s*w//W
        height = B*w*w//W**2-A*t*t//(4*W**2)
        correction = height-C*C*(w*w-s*s)//W**3-C*slopes*t//W**2
        loss = s*s//W-5*C*t//(W*n)-25*correction//(4*n*n)
        allowance = (Q(405000, 2*n)+Q(".02"))*Q(25, 4*n*n)
        assert abs(loss)+PAD < (Q(".07")-allowance)*W
        yield loss


def score(values):
    v = [x-values[0] for x in values]
    energy = sum(x*x for x in v)
    cross = [sum(v[i]*v[(i+j) % 5] for i in range(5)) for j in (1, 2)]
    square = energy+((SQ5-W)*cross[1]-(SQ5+W)*cross[0])//(2*W)
    # The exact form is nonnegative. Projection onto [0,∞) cannot
    # increase an error from rounding the irrational coefficient.
    length = bisect(max(0, square), 2)
    return (sum(values)-2*length)//5


def call(value, err):
    assert abs(abs(value)-err*W) > PAD
    return 0 if abs(value) < err*W else (1 if value < 0 else -1)


def coefficients(N):
    p = 0
    tail = Q(7, 93)
    while 8*N*N*tail > 1:
        p += 1
        tail *= Q(".07")
    assert 1 <= p < 32
    return [4**j*W//(2*j*j*comb(2*j, j)) for j in range(p, 0, -1)]


def replay():
    tests, controls, misses = [], [], []
    for j in range(31, 41):
        n = sum(comb(j-r-1, r) for r in range((j+1)//2))
        err = W
        for _ in range(j):
            err = -err*BETA//W
        q = err*PI//W
        p = 2*n*q//5
        assert Q(".55")*W < abs(p)-PAD and abs(p)+PAD < Q(".566")*W
        for size in (3, 4):
            row = center(p, n, size)
            limits = [("1.9", 2), (".08", ".2"), (".2", 3)] if size == 3 else [
                ("1.5", "1.7"), (".7", ".9"), (".1", 3)]
            for i, (value, (lo, hi)) in enumerate(zip(row, limits)):
                assert min(abs(value-Q(lo)*W), abs(value-Q(hi)*W)) > PAD
                if not Q(lo)*W < value < Q(hi)*W:
                    misses.append((j, size, i))
            controls.append((j, size, *(floor(v) for v in row)))
        if j not in (31, 32, 39):
            continue
        coeff = coefficients(2*n)
        for m in (1, 2):
            t = m*n
            assert t < 2**27
            for h in (0, 2, 10):
                for l in range(3):
                    raw = list(deficits(m*q, t, h, l))
                    fixed = []
                    for x in raw:
                        u = 0
                        for c in coeff:
                            u = x*(u+c)//W
                        fixed.append(u)
                    r, s = [score([x*4*t*t//25 for x in v]) for v in (fixed, raw)]
                    e = Q("1.733")*(Q(405000, 2*t)+Q(".02"))
                    labels = call(r, Q("1.06")*e), call(s, e)
                    forecasts = (1 if m == 1 else -1,
                                 1 if m == 1 and (not h or (h == 10 and j < 33)) else -1)
                    if labels != forecasts:
                        misses.append((j, m, h, l, labels))
                    tests.append((j, m, h, l, t, len(coeff), floor(r), floor(s), *labels))
    return tests, controls, misses


def verify(name, header, expected):
    with (HERE/name).open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        saved = [tuple(map(int, row)) for row in rows]
    assert len(saved) == len(expected)
    for i, (row, correct) in enumerate(zip(saved, expected), 1):
        assert row == correct, (name, i, row, correct)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 54 and len(controls) == 20
    verify("tests.csv", "j m h l n degree score raw call linear", tests)
    verify("controls.csv", "j L x y slack", controls)
    if args.details:
        print("Certified yes counts", [sum(r[i] == 1 for r in tests) for i in (-2, -1)])
        print("Forecast misses", misses)
    print("468 verified 54 scores and 20 control rows")
