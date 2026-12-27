"""458. Certify the signs needed by the opposite-pair location procedure."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 1 << 180
PAD = 1 << 68
PHASES = [(0, 1), (1, 2), (1, 8), (1, 3), (2, 7), (10, 11)]
MISSES = []


def expect(tag, correct):
    if not correct:
        MISSES.append(tag)


def atan_inverse(d):
    assert d**161 > W
    return sum((-1)**j*(W//((2*j+1)*d**(2*j+1))) for j in range(80))


PI = 16*atan_inverse(5)-4*atan_inverse(239)
ALPHA = (3*W-isqrt(5*W*W))//2
# Machin's formula with alternating tails costs <2000 ticks, ALPHA
# costs <1. The angles below cost <2^37 after multiplying by n<2^33,
# reducing and multiplying by 2π. Sine and cosine are 1-Lipschitz.
# With |x|≤4 the first three Taylor updates amplify by less than 100
# in total and the rest contract. Include a tick at each floor, at
# most 51²*100 in sum, and one for the tail. PAD covers all of these.


def constants():
    assert 3*W < PI-PAD < PI+PAD < 22*W//7
    assert 18*10 < 25*26
    assert sum(Q(18**j, factorial(2*j)) for j in range(12)) + 2*Q(18**12, factorial(24)) < 35
    assert Q(1061, 1000)**2*8 > 9
    R, C = Q(5, 2), Q(17, 16)
    r, d, a = Q("1.01"), Q(".25"), Q("1.005")
    assert 3*r*r-C < 2 and 6*r < Q("6.1")
    assert 4+18*Q("1.25")*d+6*d*d <= 10
    assert 2+6*Q("1.25")+6 <= 16 and 6+12+18*Q("1.25")+6*d <= 43
    for u, v, f, g, limit in [
        (1, d, C, 2*d, Q("5.5")), (1, 1+d, 2, 4, 16),
        (1+d, 2, 4, 10, 34), (1, 3, 16, 43, 130)
    ]:
        assert u+3*v/R+3*f+9*g/(2*R) <= limit
    L = Q("6.1")
    h = 35*R
    bound = Q("5.5")
    multiplier = Q("1.061")
    assert multiplier*L*bound+16 < 52
    assert 1+52*h/10**6 <= a and 1+82*h/10**6 <= r
    assert 52*11 < 82*7
    b2 = L*(1+d)*bound+6*d*bound+L*(a+1)*52*d
    assert b2 < 211 and 34+211*multiplier < 260
    bp = L*r*260+L*bound+(L*82+6*r*bound)*(1+d)+6*bound+L*(a+1)*52
    assert bp < 3000 and 130+3000*multiplier < 3320
    assert (r+1)*bound*h < 1000
    assert 2*(r*260+(1+d)*bound+(a+1)*52*d)*h < 52000
    assert 2*(r*(3320+260)+bound+82*(1+d)+(a+1)*52)*h < 680000
    assert Q(".39")**2+(Q(".804")*8/7)**2 < 1
    assert Q(".95")*Q(".796")*Q(".9")**2*Q(28, 22)-Q(".68") > Q(".09")
    assert Q(".39")*Q(".9")*Q(7, 8)*Q(14, 22)-Q(".052") > Q(".13")
    assert Q(".09")*3/4 > Q(1, 16)
    assert Q(".09")*3*9/64 > Q(2, 64*10**6)


def trig(n):
    residue = (n*ALPHA+W//2) % W-W//2
    x = 2*PI*residue//W
    assert abs(x) < 4*W and W*4**102 < factorial(102)
    values = []
    for offset in (0, 1):
        part = total = (W, x)[offset]
        for i in range(1, 51):
            j = 2*i+offset
            part = -part*x*x//(j*(j-1)*W*W)
            total += part
        values.append(total)
    return values


def show(value):
    a = (value-PAD)*10**12//W
    assert a == (value+PAD)*10**12//W
    return a


def classify(n):
    c, h = trig(n)
    # S₀−1/2 = (C/2) times a factor in [7/8,1].
    if 7*(abs(c)-PAD)*1000 > 16*402*W:
        branch = 1 if c > 0 else -1
    else:
        assert (abs(c)+PAD)*1000 < 796*W
        assert abs(h)-PAD > 390*W//1000
        branch = 0
    return c, h, branch


def locate(q, b, u, v, branch, h):
    N = 1 << q
    units = 4*N
    length = units*v
    d = Q(1, 1 << b)
    eps = d*d/(1024*N)
    cost = 2
    steps = 0

    def compare(angle):
        nonlocal cost
        pos = (angle*v+u*units) % (2*length)
        if branch:
            cost += 4
            folded = pos % (length//2)
            distance = min(folded, length//2-folded)
            if distance == 0:
                return 0
            # Lower bound using π>3. All legal reports must be
            # outside the 2ε stopping band.
            assert d*d*3*distance/(16*length) > 4*eps
            return 1 if pos % length < length//2 else -1
        if angle != 0:
            cost += 2
        distance = abs(pos % length-length//2)
        if distance == 0:
            return 0
        assert d*3*distance/(16*length) > 2*eps
        cos_sign = 1 if (pos+length//2) % (2*length) < length else -1
        return -cos_sign if h > 0 else cos_sign

    def stop(angle):
        nonlocal cost
        if branch:
            cost += 4
            assert Q(".09")*d*d*27/64 > 2*eps
            if (angle*v+u*units) % length == 0:
                angle += units//2
        return angle % units

    sign0 = compare(0)
    if sign0 == 0:
        estimate = stop(0)
    else:
        if branch:
            lo = 0 if sign0 > 0 else units//2
            hi = lo+units//2
            initial = 1
        else:
            lo, hi, initial = 0, units, sign0
        for _ in range(q+(not branch)):
            assert (lo+hi) % 2 == 0
            mid = (lo+hi)//2
            steps += 1
            value = compare(mid)
            if not value:
                estimate = stop(mid)
                break
            if value == initial:
                lo = mid
            else:
                hi = mid
        else:
            assert hi-lo == 2
            estimate = ((lo+hi)//2) % units
    error = abs((estimate*v+u*units) % length-length//2)
    assert 22*error < 28*v and cost <= 10+4*q
    return steps, cost, estimate, error


def save(name, header, rows):
    with (HERE/name).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    fib = [0, 1]
    while len(fib) <= 48:
        fib.append(fib[-1]+fib[-2])
    controls, tests = [], []
    for j, q in ((31, 21), (48, 33)):
        for offset, expected in ((0, 1), (2, 0), (4, -1)):
            n = fib[j]+offset
            assert 10**6 <= n < 2**q
            c, h, branch = classify(n)
            expect((n, "branch"), branch == expected)
            controls.append((j, offset, n, q, show(c), show(h), branch))
            for b in (3, 8):
                for u, v in PHASES:
                    data = locate(q, b, u, v, branch, h)
                    tests.append((n, b, u, v, branch, *data))
                    if v in (1, 2, 8):
                        expect((n, b, v, "exact"), data[3] == 0)
                    else:
                        goal = 3 if q == 21 and v == 11 else 1
                        expect((n, b, v, "path"), data[0] == q+(not branch))
                        expect((n, b, v, "error"), data[3] == goal)
    assert len(controls) == 6 and len(tests) == 72
    save("controls.csv", "j l n q C H branch", controls)
    save("tests.csv", "n b u v branch steps reads angle error", tests)
    print("458 checked six carrier phases and 72 searches")
    print("Forecast misses", len(MISSES), MISSES)
