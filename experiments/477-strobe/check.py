"""477 replay by signed phase subtraction, rotation and bit comparisons."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**400
PAD = 2**180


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


def minus_log(a, b):
    assert 0 < 2*a <= b
    # Powers here are exact dyadics until converted to whole ticks.
    return sum(a**j*W//(j*b**j) for j in range(1, 421))


PI = 4*(atan(2)+atan(3))
LOG2 = minus_log(1, 2)
LOG1000 = 10*LOG2-minus_log(3, 128)


# Error in ticks of size 1/W. The two atan sums cost <221 each.
# The log sums each cost <421 since the remaining tails are below
# 2^-420. Thus π, log 2 and log 1000 cost <2^13 ticks. The largest
# exact frequency integer and all time factors used are below 2^42.
# Integer square-root error is <1 tick, and the rationalized z costs
# <2 ticks. Turn fractions cost <2^45 ticks even after time scaling.
# With argument reduction the sine and cosine are periodic, so the
# same bound applies to a lift of the angle at a branch cut. The
# Taylor floors cost at most 2*145² plus a tail tick, and input
# error passes through with factor one. Doubling and addition give
# <2^55 ticks in the model contrasts. |X|<.86 leaves a factor below
# two for the square root derivative. The remaining products,
# additions and divisions (including by log 2>.69) cost <2^80
# ticks even for the final time and bit threshold. PAD covers these
# errors including at all branch decisions.


def constants():
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert Q(".69")*W < LOG2-PAD and LOG2+PAD < Q(".70")*W
    assert Q("6.9")*W < LOG1000-PAD and LOG1000+PAD < 7*W
    d, n = Q(425, 64), 10**6
    assert d > Q("6.6") and d < Q("3.4")*Q("1.99")
    assert 1-d/n**2 > Q(".99")**2 > Q(25, 36)
    assert 3*Q("2.001")*Q("3.01") < 19
    assert Q(19, n) < Q(".0001") and 2*Q(".0011") < Q(".003")
    assert 1-(Q(".09")*Q("3.142"))**2 > Q(".9011")
    t = Q(".11")*Q("3.14")
    assert (t-t**3/6)**2 > Q(".1011")
    assert 2*t < Q("1.57")
    assert Q(".22")*15 == Q("3.3") and Q(".09")*38 > Q("3.4")
    assert 38*(2**14) < n
    assert Q(".18")*Q("3.14") > Q(".56")
    assert Q(".44")*Q("3.142") < Q("1.39")
    u = Q(".56")
    assert 1-u*u/2+u**4/24 < Q(".857")
    assert Q(".003") < 1-Q("1.39")**2/2
    assert 5*Q(".86")**2 < 4
    assert 4*Q(".003") < Q(".014")
    term = Q(22, 15*(1 << 15))
    assert 2*Q("3.142")*Q("3.4")*term < Q(".0011")
    assert Q("3.14")*(15-Q("3.4")/n)/76 > Q(".61")
    w = Q(".61")
    assert w-w**3/6 > Q(".56")
    assert Q(".97")**2 < Q(".96") and Q(".97")*Q(".56") > Q(".223")
    assert 7*Q(".003")+Q(".0011") < Q(".023")
    assert Q("3.14")*5 > Q(".20")*76
    assert Q("3.142")*5*(Q(1, 15)+term) < Q("1.06")
    assert Q(3*9, 2*n*n) < Q(".001")


def zeta(n):
    assert 10**6 <= n < 2**42
    complement = bisect(n*n*W*W-425*W*W//64, 2)
    z = 425*W**2//(64*(n*W+complement))
    assert Q("3.3")*W < n*z-PAD and n*z+PAD < Q("3.4")*W
    return z


def angle(ticks):
    z = (ticks+W//2) % W-W//2
    x, y = wave(PI*z//W)
    return (x*x-y*y)//W, 2*x*y//W


def sign(x):
    assert abs(x) > PAD
    return 1 if x > 0 else -1


def orient(q, origin, bit, residue):
    x, y = origin
    c, s = angle(residue*W//2**bit)
    first = (c*x+s*y)//W
    second = (s*x-c*y)//W
    assert abs(5*abs(first)-W) > 5*PAD
    if 5*abs(first) < W:
        return Q(1, 152*q), -sign(second)
    return Q(0), sign(first)


def contrast(n, z, tick):
    # Rotate by the fractional number of turns first. The integer
    # part of n*tick contributes no phase, in contrast to z*tick.
    a, b = angle(n*(tick % 1)*W//1)
    c, s = angle(z*tick//1)
    return (a*c+b*s)//W


def stored(x):
    assert PAD < x and x+PAD < Q(".86")*W
    return x, bisect(W*W-x*x, 2)


def down(x, scale):
    left = (x-PAD)*scale//W
    assert left == (x+PAD)*scale//W
    return left


def test(n, stress):
    z = zeta(n)
    delta = 9*stress*W//5000
    for p in range(41):
        q = 2**p
        x = angle(q*z)[0]+(-1)**p*delta
        assert abs(5*x-4*W) > 5*PAD
        if 5*x < 4*W:
            break
    else:
        raise AssertionError("did not bracket the count")
    assert 15*q < n < 38*q and Q(".09")*W < q*z-PAD and q*z+PAD < Q(".22")*W
    xy = stored(x)
    reads, shifted, last = p+1, 0, Q(q)
    residue, block = 0, 1
    while block < 38*q:
        j = block.bit_length()
        extra, reference = orient(q, xy, j, residue)
        tick = q+j+Q(1, 2*block)+extra
        assert last < tick < 2**42
        last = tick
        measured = contrast(n, z, tick)+(-1)**reads*delta
        if sign(measured)*reference < 0:
            residue += block
        block *= 2
        assert residue == n % block
        reads += 1
        shifted += int(extra > 0)
    time = last*5*PI//2
    assert time-PAD > W*Q(".20")*n and time+PAD < W*Q(".53")*n
    assert reads == 2*p+7 and reads <= 2*(n-1).bit_length()
    # Compare the integer bit count directly in log units.
    bits = (2*LOG1000+time)//(2*LOG2)+1
    assert (bits.bit_length() < 43 and
            2*(bits-1)*LOG2+PAD < 2*LOG1000+time < 2*bits*LOG2-PAD)
    return n, stress, p, reads, shifted, down(time, 10**6), bits, residue


def control(p):
    q = 2**p
    n = 425*2**(p-4)+3
    m = n+4
    for r in range(p):
        assert 5*(angle(2**r*W//(8*q))[0]-PAD) > 4*W
    assert 5*(angle(W//8)[0]+PAD) < 4*W
    half_root = bisect(W**2//2, 2)
    xy = (half_root, half_root)
    for j in range(1, 4):
        if j < 3:
            assert n % 2**j == m % 2**j == 2**j-1
        else:
            assert {n % 8, m % 8} == {3, 7}
        extra, reference = orient(q, xy, j, n % 2**(j-1))
        assert bool(extra) == (j == 3)
        if j < 3:
            assert reference > 0 and angle((n % 2**j)*(W//2**j)-W//8)[0] < -PAD
    costs, model = [], []
    for a in (n, m):
        z = zeta(a)
        phase = abs(q*z-W//8)+Q(25, 8)*z
        costs.append(PI*phase//W+19*W//a)
        tick = q+Q(25, 8)+extra
        model.append(contrast(a, z, tick))
    cost, gap = max(costs), abs(model[0]-model[1])//2
    radius = Q(19, n)+Q(19, m)
    assert cost+PAD < Q(".001")*W
    assert abs(cost-W*Q(".00004")) > PAD
    assert abs(gap-(Q(".88")+radius)*W) > PAD
    assert abs(gap-(Q(".90")-radius)*W) > PAD
    forecast = cost < W*Q(".00004") and Q(".88")+radius < Q(gap, W) < Q(".90")-radius
    return (p, n, m, -down(-cost, 10**12), down(gap, 10**12)), forecast


def replay():
    tests, controls, misses = [], [], []
    cases = [10**6, 1346269, 1740803, 1740807, 2178309, 63245986, 10**9, 10**12, 2**40-1]
    for n, forecast in zip(cases, [15, 16, 16, 16, 17, 21, 25, 35, 35]):
        for stress in (-1, 0, 1):
            row = test(n, stress)
            if row[2] != forecast or row[-1] != n or not Q(".14")*n < row[-2] < Q(".39")*n:
                misses.append((n, stress, "path"))
            if n in (1740803, 1740807) and not row[4]:
                misses.append((n, stress, "shift"))
            tests.append(row)
    for p in range(16, 25):
        row, predicted = control(p)
        if not predicted:
            misses.append((p, "control"))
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
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 27 and len(controls) == 9
    verify("tests.csv", "n s p reads shifted time bits call", tests)
    verify("controls.csv", "p n m cost gap", controls)
    if options.details:
        print("Probe counts", [row[3] for row in tests[1::3]])
        print("Raw bits", [row[-2] for row in tests[1::3]])
        print("Forecast misses", misses)
    print("477 verified 27 chronological paths and nine two-count controls")
