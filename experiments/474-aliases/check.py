"""474 independent replay using integer near-return inequalities and doubled angles."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**200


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


def fibonacci(j):
    a, b = 0, 1
    for bit in bin(j)[2:]:
        x, y = a*(2*b-a), a*a+b*b
        a, b = (y, x+y) if bit == "1" else (x, y)
    return a


def small_angle(j):
    z = W
    for _ in range(j):
        z = -z*BETA//W
    return PI*z//W


# Each tick is 1/W. π and γ cost <2^12 ticks by the alternating
# tails, integer root and floors. β costs <2. Powers up to index 40
# contract with at most 3 ticks lost per step. A,B,C and Fibonacci
# small angles all cost <2^20 by multiplication, exponential Horner
# steps of size ≤2/j, the verified exponential tail and the inverse
# contraction on [1,infinity). Other phases use m<2^28 times a square
# root of error <1, or a shift below 2^16 times γ. Allow 2^34 ticks
# after exact modular reduction. wave adds <2*145² plus a tail tick
# to its argument error. Doubling and angle addition cost <2^40 in
# total. Even on the k² scale with k<2^27, the expanded formula costs
# <2^102 ticks. For squared clock comparisons π² times 2^(2s+2)
# with s≤30 costs under 2^80 ticks. PAD covers all guards.


def constants():
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert Q(".222")*W < A-PAD and A+PAD < Q(".224")*W
    assert PAD < C < W//64-PAD
    assert Q("1.242")*W < B-PAD and B+PAD < Q("1.244")*W
    m, k = Q(1001, 1000), 400000
    assert 1+Q(3, 2)/(k*k-Q(17, 16)) < m*m < 2
    assert 1+2*m**3 < Q("3.01")
    assert Q(17, 16)*m < Q("1.064")
    assert Q("1.064")*(1+m)*5 < 12
    assert Q(4, 25)-Q(17, 16*10**12) > Q(1, 9)
    assert Q("3.142")*6 < 19
    assert 1+Q(1, 2)+Q(1, 8) > Q(3, 2)
    n = fibonacci(31)
    assert Q(108, n)+Q("3.142")*3*128**2/(4*n) < Q(".037")
    assert Q(".707")**2 < Q(1, 2) and Q(54*128, n)+Q("3.142") < 4


def close(d, M, b):
    # For dα compare √5 d with an integer of the parity of d.
    # For d(√b−1) compare √b d with either neighboring integer.
    factor = 2 if b == 5 else 1
    v = b*d*d
    floor = bisect(v, 2)
    for j in (floor, floor+1):
        if b == 5 and (j-d) % 2:
            continue
        if (M*j-factor)**2 < M*M*v < (M*j+factor)**2:
            return True
    return False


@lru_cache(None)
def witness(M, b):
    return next(d for d in range(3, 3*M*M+1, 3) if close(d, M, 5) and close(d, M, b))


def angular(ticks):
    z = (ticks+W//2) % W-W//2
    assert W//2-abs(z) > PAD
    return PI*z//W


def doubled(x):
    c, s = wave(x)
    return (c*c-s*s)//W, 2*c*s//W


def unit(x):
    val = (x-PAD)*10**12//W
    assert val == (x+PAD)*10**12//W
    return val


def pair(j, n, M):
    b = 2 if j % 4 == 0 else 3
    assert (n % 3 == 0) == (b == 2)
    d = witness(M, b)
    m = n+d
    assert n < m < fibonacci(j+1) and d <= 3*M**2 and d % 3 == 0
    first = 10**12 if b == 2 else 10**12//4
    second = (W+doubled(small_angle(j))[0])//2
    v = bisect(b*W*W, 2)-W
    c, s = doubled(angular(n*v))
    z, y = doubled(angular(d*v))
    third = (W+c)//2
    later = (W+(c*z-s*y)//W)//2
    gap = abs(third-later)
    assert (gap+PAD+Q(54*W, m))*M < 4*W
    assert Q(".707")-Q(d*3142, 4000*n)-Q(54, n)-Q(54, m) > Q(".67")
    return j, M, n, b, d, m, first, unit(second), unit(third), unit(gap)


def control(j, a):
    t = a*fibonacci(j)
    assert 10**6 < t < 2**28
    k = Q(2*t, 5)
    c, s = doubled(a*small_angle(j))
    cc = (c*c-s*s)//W
    center = B*(W+c)//(2*W)-k*k*(W-c)/2+k*C*s/W-C*C*c//W**2-A*(W-cc)//(32*W)
    good = abs(center)-81000*W/k
    assert good > PAD and abs(center) > PAD
    stop = next(i for i in range(1, 64) if (good-PAD)*2**i > 2*k*k*W)
    assert (good+PAD)*2**(stop-1) < 2*k*k*W
    bits = next(i for i in range(1, 30) if 2**i >= t)
    lam2 = k*k-Q(17, 16)
    zero = max(i for i in range(1, 30) if 4**(i+1)*PI**2 < lam2*W**2)
    assert 4**(zero+1)*(PI+PAD)**2 < lam2*W**2 < 4**(zero+2)*(PI-PAD)**2
    return j, a, t, bits, stop, zero, 1 if center > 0 else -1


def replay():
    tests, controls, misses = [], [], []
    for j in range(31, 41):
        n = fibonacci(j)
        for M in (32, 64, 128):
            tests.append(pair(j, n, M))
        for a in (1, 2):
            row = control(j, a)
            _, _, t, bits, stop, zero, label = row
            if not 2*bits-5 <= stop <= 2*bits or bits-zero not in (4, 5) or label != 3-2*a:
                misses.append(row)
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
    args = parser.parse_args()
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 30 and len(controls) == 20
    verify("tests.csv", "j M n b d m first second third gap", tests)
    verify("controls.csv", "j a t bits stop zero call", controls)
    if args.details:
        print("Distinct offsets", sorted({r[4] for r in tests}))
        print("Stopping steps", [r[4] for r in controls])
        print("Forecast misses", misses)
    print("474 verified 30 aliases and 20 controls")
