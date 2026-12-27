"""470 replay from signed phase errors, angle addition and a prime sieve."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**260
D = 1346269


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
    u, v = 0, 1
    for digit in bin(j)[2:]:
        a, b = u*(2*v-u), v*v+u*u
        u, v = (b, a+b) if digit == "1" else (a, b)
    return u


def signed_error(j):
    y = W
    for _ in range(j):
        y = -y*BETA//W
    return y


def sieve(limit):
    flags = [True]*(limit+1)
    flags[:2] = [False, False]
    p = 2
    while p*p <= limit:
        if flags[p]:
            for t in range(p*p, limit+1, p):
                flags[t] = False
        p += 1
    return [n for n, flag in enumerate(flags) if flag]


def prime_label(n, primes):
    assert 100000 < n < 100000**2
    return int(all(n % p for p in primes))


# Error budget in units of 1/W. The two alternating arctangent sums
# cost <221 ticks each by the tails and floors. The root error is
# <1 tick. Thus π and γ cost <2^12 ticks. Signed powers through 47
# cost <150 by contraction. Exponential Horner factors are at most
# 2/j and all but the first contract weakly. The floors cost <300
# plus one tail tick and eight times the argument error. Reciprocation
# contracts on [1,infinity). A,B,C and signed phases cost <2^20.
#
# Both corrected angles cost <2^24. wave incurs <2*145^2 ticks
# beyond input error, by summing the floor errors with multipliers
# ≤2/j and a tail tick. The angle addition and squares use values
# bounded by 2 and arguments with <2^25 ticks of error. Allow 2^40
# ticks on the pure difference and 2^36 on h. Dividing by the
# rational upper bound in ratio costs a factor below 2^102 since
# n<2^34 and that bound exceeds 10d/n³. PAD protects all the final
# rounding and guards. The rippled bounds use exact rationals.


def constants():
    assert fibonacci(31) == D and D % 2
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert Q(".222")*W < A-PAD and A+PAD < Q(".224")*W
    assert PAD < C < W//64-PAD
    assert Q("1.242")*W < B-PAD and B+PAD < Q("1.244")*W
    z = -signed_error(31)*PI//W
    assert Q("1.04e-6")*W < z-PAD and z+PAD < Q("1.051e-6")*W
    floor = 10**7
    assert (Q("3.142")+Q(5, 128))/floor < Q(".319e-6")
    assert Q("1.04e-6")-Q("3.142")/floor > Q(".725e-6")
    assert Q("1.051e-6")+Q(".319e-6") <= Q("1.37e-6")
    assert Q(".319e-6")+Q("1.37e-6") < Q("1.7e-6")
    assert Q("1.7e-6") < min(Q(3, D), Q(3, 1751000))
    assert 1-2*Q("1.37e-6")**2 > 0
    assert Q("1.242")-Q("1.3")*Q("1.37e-6")**2 > 0
    t = Q(".725e-6")
    assert t*t-t**4/3 > Q(".724e-6")**2
    assert Q(".724e-6")**2-Q(".319e-6")**2-Q(162002*125, 8*floor**3) > Q("4e-13")
    x = Q(D, floor)
    assert x < Q(".135") and 25*(2+x) > 40*(1+x)**2
    assert Q(162004*125, 8*D) < Q("1.89")
    assert Q("1.24")*10-Q("1.89") > 10 and Q("1.244")*Q(25, 2)+Q("1.89") < 18


def down(x, digits):
    a = (x-PAD)*10**digits//W
    assert a == (x+PAD)*10**digits//W
    return a


def pure_difference(n, m, u, v):
    w, s = wave(u)
    x, y = wave(v-u)
    w2, s2 = (w*x-s*y)//W, (w*y+s*x)//W

    def height(t, w, s):
        cosine = w*w//W
        double = 2*s*w//W
        g = B*cosine//W-A*double*double//(16*W**2)
        return 25*g//(4*t*t)

    return (s2*s2-s*s)//W+height(n, w, s)-height(m, w2, s2)


def replay():
    tests, controls, misses = [], [], []
    primes = sieve(100000)
    for j in range(38, 48):
        for l in (0, 1):
            n = fibonacci(j)+2*l*fibonacci(j-1)
            m = n+D
            assert 10**7 <= n < m < 2**34
            r = signed_error(j)+2*l*signed_error(j-1)
            assert (abs(r)+PAD)*10**7 < W
            u = r*PI//W-5*C//(2*n)
            v = (r+signed_error(31))*PI//W-5*C//(2*m)
            assert abs(u)+PAD < W*Q(".319e-6")
            assert W*Q(".725e-6") < -v-PAD and -v+PAD < W*Q("1.37e-6")
            h = 1751*(abs(u)+abs(v))
            assert h+PAD < W*Q(".003")
            L = bisect(2**14*n**3-1, 11)+1
            x = Q(D, n)
            gap = Q(25, 4)*(2+x)/(1+x)**2
            error = Q(125, 8*D)*(1+(1+x)**-3)
            low = Q(31, 25)*gap-81002*error
            high = Q(311, 250)*gap+81002*error
            assert 10 < low < high < 18
            share = 1 if high*4*x*(1+x)**2 <= 1 else -1 if low*4*x*(1+x)**2 > 1 else 0
            first, second = prime_label(n, primes), prime_label(m, primes)
            if first:
                assert second == 0 and not m % 2
            expected = {(38, 0): -1, (39, 0): -1, (38, 1): 0}.get((j, l), 1)
            if expected != share or (first and share != 1):
                misses.append((j, l, "shared", share))
            if j in (43, 47) and l == 0 and not first:
                misses.append((j, l, "prime"))
            tests.append((j, l, n, m, first, second, down(abs(r), 20), L, -down(-h, 12),
                          low*10**9//1, -(-high*10**9//1), share))
            center = pure_difference(n, m, u, v)
            allowance = 81001*error*D*W/n**3
            left, right = center-allowance, center+allowance
            assert left-PAD > W*Q("4e-13")
            ratio = down(left*n**3/(high*D), 0)
            if ratio <= 1000 or (first and ratio <= 10**6):
                misses.append((j, l, "ratio", ratio))
            controls.append((j, l, down(left, 24), -down(-right, 24), ratio))
    if sum(row[4] for row in tests[::2]) < 2 or not any(row[4] for row in tests[1::2]):
        misses.append("prime totals")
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
    assert len(tests) == 20 and len(controls) == 20
    verify("tests.csv", "j l n m first second distance L h low high shared", tests)
    verify("controls.csv", "j l pure_low pure_high ratio", controls)
    if args.details:
        print("Prime to even", [(row[2], row[3]) for row in tests if row[4]])
        print("Shared counts", {s: sum(t[-1] == s for t in tests) for s in (-1, 0, 1)})
        print("Forecast misses", misses)
    print("470 verified 20 count pairs and 20 comparisons")
