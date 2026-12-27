"""Replay 465 by projecting the three moments of the real SI multiplier."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**260
D = 832040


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
M_INV = 693*PI//512

# Error in ticks of 1/W. π, γ cost <2^12 by the alternating tails.
# Square root and β cost <2 ticks each. Signed powers of β through
# index 48 cost <150, being contractions. Reduced phases cost <2^16
# by multiplication. Exponential Horner steps have factors at most
# 2/j, thus floors cost <300 ticks and the tail <1. Allow eight
# times the argument error and a contracting reciprocal. All base
# constants above as well as u,v cost <2^20.
#
# wave(x) costs <2*145² ticks plus one for the tail, plus argument
# error by the mean value theorem. In <2048 angle additions the
# norm of the error therefore stays below 2^32 (each unit rotation
# incurs <2^18 more ticks on vectors of length <2). The smallest
# sine exceeds 2^-12. Each real multiplier has magnitude <2^23
# and error <2^72, by quotient differentiation. Squaring costs
# <2^97 ticks. Each Fourier amplitude is bounded by ten with error
# <2^24 ticks. Multiplying, summing at most 2048 terms, then
# multiplying by either mean gives moment errors below 2^118.
# These estimates also cover zeros caused by quarter-turn symmetry.
#
# |c/(2K²)|<1. All moments before this factor are <2^64 in value.
# Allow 2^130 ticks for angles and slope sums, including errors on
# c. The expanded brightness uses only bounded coefficients and
# 1/K<1 with slope sums below one. Allow 2^145 ticks there. Final
# scale factors K³ and n³/d are below 2^99. PAD is larger than the
# resulting errors including subtraction. The table bounds on the
# common gap are evaluated as exact fractions.


def odd_series():
    # Coefficients of (z−z^-1)^11, divided by (2i)^11 = −2048i.
    terms = {0: 1}
    for _ in range(11):
        nxt = {}
        for j, a in terms.items():
            nxt[j+1] = nxt.get(j+1, 0)+a
            nxt[j-1] = nxt.get(j-1, 0)-a
        terms = nxt
    assert all(terms[-j] == -x for j, x in terms.items())
    return {j: -Q(x, 1024) for j, x in terms.items() if j > 0}


ODD = odd_series()


def even(l):
    return Q(prod(r*r for r in range(1, 12, 2)),
             prod(l*l-r*r for r in range(1, 12, 2)))


def constants():
    assert Q(".222")*W < A-PAD and A+PAD < Q(".224")*W
    assert Q("1.242")*W < B-PAD and B+PAD < Q("1.244")*W
    assert PAD < C < W//64-PAD
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert 4*W < M_INV-PAD and M_INV+PAD < Q("4.3")*W
    assert even(0) == 1 and prod(range(1, 12, 2))**2 < 2**27
    assert 2*max(r*r for r in range(1, 12, 2)) < 16**2
    assert Q(2*prod(range(2, 11, 2)), prod(range(1, 12, 2))) == Q(512, 693)
    caps = {1: 32, 3: 1024, 5: 32768, 7: 2**21}
    for s, maximum in caps.items():
        tail = Q(2**34, 15**(11-s)*(11-s))
        assert sum(2*abs(even(l))*l**s for l in range(2, 16, 2))+tail < maximum
        assert sum(abs(b)*l**s for l, b in ODD.items())*Q("4.3") < maximum
    a = Q(2, 5)
    assert 2*(caps[1]+a**4*caps[5]) < 1750
    assert 8*a*(caps[3]+a**4*caps[7]) < 180000
    assert Q(180000, 128) < 1500 < 800000**2
    assert Q(".45")*Q("3.142")+Q(5, 128) < Q("1.5")
    cap = Q(3, D)
    assert 5*cap < Q(".00002") and 1751*cap < Q(".007")
    v = Q(".007")
    assert v+7*v**2+6*v**3+v**4 < Q(".25")
    assert Q("1.242")-Q("1.3")*(5*cap)**2 > Q("1.24")
    assert cap*(Q(2**20, 11)*Q(3, 5)**3+Q(1500, 64*800000)) < Q(".08")
    assert Q(1, 64)*(1+Q(1, 4*800000)) < Q(".02")
    assert (Q(".02")+Q(1, 64))/256 < Q(".001")
    assert Q("1.244")+Q(".224")/8 < Q("1.3")
    assert Q(".001")+Q(2, 3)*Q(".02")**3+Q("1.3")*Q(".02") < 1
    assert Q(".08")*(1+Q("1.3")/800000**2) < 1
    error = Q(162004, D)/a**3
    assert Q("1.24")*Q(125, 18)-error > 5
    assert Q("1.244")*Q(25, 2)+error < 19


def fibonacci(j):
    n = (1, 0)
    for bit in bin(j)[2:]:
        b, a = n
        n = b*b+a*a, a*(2*b-a)
        if bit == "1":
            n = sum(n), n[0]
    return n[1]


def reduced(j):
    x = W
    for _ in range(j):
        x = (-x*BETA)//W
    return PI*x//W


def moments(limit):
    # For F=f^L−1 and G=g, store each of F, SI F, (SI)^2 F,
    # and similarly for G, at the four requested angles.
    out = [[[0, 0, 0] for _ in range(4)] for _ in range(2)]
    c, s = wave(GAMMA)
    x, y = W, 0
    assert 16 <= limit < 2048
    for l in range(1, limit+1):
        x, y = (x*c-y*s)//W, (y*c+x*s)//W
        assert (abs(y)-PAD)*2*l > W
        if l % 2:
            if l not in ODD:
                continue
            coefficient = ODD[l]*M_INV//1
        else:
            coefficient = 2*even(l)*W//1
        ratio = 4*l*x*W//(5*y)
        values = [coefficient]
        for _ in range(2):
            values.append(values[-1]*ratio//W)
        for a in range(4):
            sign = (1, 0, -1, 0)[(a*l-l%2) % 4]
            for i, value in enumerate(values):
                out[l%2][a][i] += sign*value
    return out


def light(n, z, slopes):
    c, s = wave(z)
    w = c*c//W
    p = c*s//W
    g = B*w//W-A*p*p//(4*W**2)
    curve = g-C*C*(2*w-W)//W**2-C*slopes*p//W**2
    return w+5*C*p//(W*n)+25*curve//(4*n*n)


def position(n, q, u, v, basis, a):
    lam = 25*C//(8*n*n)
    m0, m1, m2 = [(u*x+v*y)//W for x, y in zip(basis[0][a], basis[1][a])]
    phase = q+m0-lam*m1//W
    slopes = m1-lam*m2//W
    assert abs(slopes)+PAD < W//2
    # g is untruncated, so it cancels out of the truncation error.
    truncation = basis[0][a][0]+W-(a % 2)*M_INV
    residual = u*truncation//W-lam*lam*m2//W**2
    return 8*n**3*residual//125, light(n, phase, slopes)


def floor(x, digits):
    lo = (x-PAD)*10**digits//W
    assert lo == (x+PAD)*10**digits//W
    return lo


def replay():
    tests, controls, misses = [], [], []
    assert fibonacci(30) == D
    for j in [*range(32, 41), 48]:
        n = fibonacci(j)
        m = n+D
        assert 2*D < n < m < fibonacci(j+1) and m < 2**33 and n > 2000000
        limit = bisect(2**14*n**3-1, 11)+1
        q = reduced(j)
        t = q+reduced(30)
        u, v = q-5*C//(2*n), t-5*C//(2*m)
        h = 1751*(abs(u)+abs(v))
        assert h+PAD < Q(".007")*W
        if 1000*limit >= n:
            misses.append((j, "limit"))
        x = Q(D, n)
        diff = Q(25, 4)*(2+x)/(1+x)**2
        err = Q(81002*125, 8*D)*(1+(1+x)**-3)
        low, high = Q(31, 25)*diff-err, Q(311, 250)*diff+err
        assert 5 < low < high < 19
        shared = 1 if 4*x*(1+x)**2*high <= 1 else -1 if 4*x*(1+x)**2*low > 1 else 0
        if shared != (1 if j >= 39 else -1):
            misses.append((j, "shared", shared))
        tests.append((j, n, m, limit, floor(u, 18), floor(v, 18), -floor(-h, 12),
                      low*10**9//1, -(-high*10**9//1), shared))
        basis = moments(limit)
        pure = n**3*(light(n, q, 0)-light(m, t, 0))//D
        assert abs(pure-25*W) > PAD
        if pure < 25*W:
            misses.append((j, "pure"))
        for a in range(4):
            first, left = position(n, q, u, v, basis, a)
            second, right = position(m, t, v, u, basis, a)
            assert max(abs(first), abs(second))+PAD < Q(".08")*W
            if a in (0, 2):
                assert min(abs(first), abs(second)) > PAD
                if ((-1)**j)*first > 0 or second > 0:
                    misses.append((j, a, "sign"))
            change = n**3*(left-right)//D
            assert min(abs(change-5*W), abs(change-19*W)) > PAD
            if not 5*W < change < 19*W:
                misses.append((j, a, "change"))
            controls.append((j, a, floor(first, 12), floor(second, 12),
                             floor(change, 9), floor(pure, 9)))
    return tests, controls, misses


def verify(file, heading, expected):
    with (HERE/file).open("r", newline="", encoding="ascii") as stream:
        rows = csv.reader(stream)
        assert next(rows) == heading.split()
        saved = [tuple(map(int, row)) for row in rows]
    assert len(expected) == len(saved)
    for i, (a, b) in enumerate(zip(expected, saved), 1):
        assert a == b, (file, i, a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 10 and len(controls) == 40
    verify("tests.csv", "j n m L u v h low high shared", tests)
    verify("controls.csv", "j a small large change pure", controls)
    if options.details:
        print("Reading compatibility", [(row[0], row[-1]) for row in tests])
        print("Forecast misses", misses)
    print("465 verified ten count pairs and 40 angle checks")
