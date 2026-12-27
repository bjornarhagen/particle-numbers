"""Replay 461 from the two separate arrivals and the fitted Fourier coefficients."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**288
PAD = 2**164


def root(n):
    a, b = 0, 1 << ((n.bit_length()+1)//2)
    while b-a > 1:
        t = (a+b)//2
        if t*t <= n:
            a = t
        else:
            b = t
    assert a*a <= n < (a+1)**2
    return a


def atan_inv(d):
    total = 0
    power = d
    for j in range(160):
        total += W//(power*(2*j+1))
        power *= -d*d
    assert power > W
    return total


def multiply(x, y):
    return x*y//W


def exp_positive(x):
    assert 0 < x < 2*W and 2**130*W < factorial(129)
    term = total = W
    for j in range(1, 129):
        term = term*x//(j*W)
        total += term
    return total


def angles(x):
    assert abs(x) < 4*W
    t = x//8
    step = W
    c = s = 0
    assert W < factorial(101)*2**101
    for j in range(101):
        if j % 2:
            s += (-1)**(j//2)*step
        else:
            c += (-1)**(j//2)*step
        step = step*t//((j+1)*W)
    for _ in range(3):
        c, s = (c*c-s*s)//W, (2*c*s)//W
    return c, s


PI = 4*(atan_inv(2)+atan_inv(3))
BETA = (root(5*W*W)-W)//2
G = multiply(PI, W-BETA)
CG, SG = angles(G)
A = (W*W)//exp_positive(5*G//4)
B = W+5*(W-A)//16
C = -W+85*G//64-3*(W-A)//4
RT3 = root(3*W*W)

# Error accounting in ticks. The arctangents cost 161 ticks each, π
# less than 2^11, β and √3 under 2. Multiplication by β at most 40
# times and by π costs less than 2^14 in any carrier angle. For the
# positive exponential a single Taylor step amplifies by at most 2,
# and all after the first contract. The summed floor errors cost
# less than 2*129² plus one tick of tail. Allow a factor 8 for input
# error. The reciprocal contracts, so A,B,C cost less than 2^22 each.
#
# For a fixed angle the short Taylor sums cost under 102² ticks and
# a tail tick. Each doubling costs a factor ≤5 and one tick, so allow
# 2^22 plus the initial argument error by Lipschitz continuity. The
# projected angles, slopes and final sine and cosine then cost under
# 2^30 ticks (at most two successive trigonometric evaluations).
# n<2^28 and |k|<2^27. In D₂ even the squared speed multiplies this
# budget by at most 2^58. All products and additions together
# therefore cost <2^96. Averaging, dividing by k² and multiplying by
# k² again costs less than 2^98 including floors. For the polynomial,
# coefficients are ≤1 and |d|<.07. The Horner multipliers contract
# and its input sensitivity is ≤1.053, giving <2^101 ticks after
# rescaling. The three fitted coefficients, including division by
# √3 on numbers bounded by k², cost <2^105. The norm is Lipschitz
# even for the zero vector. The integer square root costs one tick.
# PAD is used only to check signs and exact integer rounding cells.


def constants():
    def in_bounds(x, a, b):
        assert Q(a)*W < x-PAD <= x+PAD < Q(b)*W
    in_bounds(A, ".222", ".224")
    in_bounds(B, "1.242", "1.244")
    in_bounds(C, 0, Q(1, 64))
    in_bounds(CG, 0, ".4")
    in_bounds(SG, ".9", 1)
    assert 4*Q(".4")/(5*Q(".9")) < Q(".4")
    # Uniform gates, fitted signs, and full picture bounds.
    cap = Q(1, 64)
    k = 400000
    d = Q(566, 1000)
    assert Q("1.242")*(1-1/Q(k)**2)-(d+cap)**2-Q(".056")/k**2 > Q(".9")
    top = Q("1.244")+cap**2
    assert top < Q("1.245") and top-(Q(11, 5)-cap)**2 < Q("-3.5")
    assert (Q("1.244")+Q(".056")+cap*Q(".4"))/16 < Q(".082")
    assert Q(".082")+Q(81000, k) < Q(".285")
    assert Q(1, 16)+Q("1.55")/k**2 < Q(".063")
    assert Q(1, 8)*Q(2, 5)**2 == Q(".02")
    z = Q(".07")
    assert z*(2-z)/(3*(1-z)**2) < Q(".053")
    assert 1-Q(7, 8)*Q(".947") < Q(".172")
    retained = 1-Q(5, 3)*Q(".172")
    for cost, a, b in [(0, ".14", "1.99"), (Q(".02"), ".07", "1.92")]:
        change = Q(5, 3)*(Q("1.053")*(Q(".285")+cost)+cost)
        assert Q(".90")*retained-change > Q(a)
        assert Q("3.5")*retained-change > Q(b)
    assert 25*(top+Q(81000, k)) < 37
    assert Q(25, 4)*((4*d+cap)**2+Q(".014")+Q(81000, k)) < 37
    assert top+Q(".014")+cap/4+Q(81000, k)+Q(".02") < 2
    assert cap+Q(2, k) < 1


def fibonacci(j):
    return sum(comb(j-i-1, i) for i in range((j+1)//2))


def phase(j):
    y = W
    for _ in range(j):
        y = multiply(y, -BETA)
    return multiply(PI, y)


def polynomial(N):
    degree = 0
    tail = Q(7, 93)
    while tail*8*N*N > 1:
        degree += 1
        tail *= Q(7, 100)
    # The ratio of successive central binomial coefficients gives
    # the recurrence in the plan.
    return [W*4**j//(2*j*j*comb(2*j, j)) for j in range(degree, 0, -1)]


def reading(n, z, slopes):
    w, s = angles(z)
    speed = (2*n*s)//5-multiply(C, w)
    t = multiply(s, w)
    gain = multiply(B, multiply(w, w))+multiply(C*C//W, s*s//W)
    loss = speed*speed//W+multiply(A, t*t//W)//4+multiply(multiply(C, slopes), t)
    return gain-loss


def fit(samples):
    a, b, c = samples
    intercept = (a+b+c)//3
    x = a-intercept
    y = (b-c)*W//RT3
    return intercept-root(x*x+y*y)


def scores(n, q, b, l, coeffs):
    assert n < 2**28 and 2*n < 5*2**27
    scaled, curved = [], []
    for i in range(3):
        c, _ = angles((4*i+l)*PI//12)
        h = (c//2**b) if b else 0
        r = multiply(h, SG)
        slopes = 4*multiply(h, CG)//5
        plus = reading(n, q+r, slopes)
        minus = reading(n, q-r, -slopes)
        deficit = -(plus+minus)//2
        scaled.append(deficit)
        assert abs(deficit)+PAD+(Q(405000, 2*n)+Q(".02"))*W < Q(".07")*4*n*n*W/25
        d = 25*deficit//(4*n*n)
        y = 0
        for value in coeffs:
            y = multiply(d, value+y)
        curved.append(y*4*n*n//25)
    return fit(curved), fit(scaled), -min(scaled)


def floor(x):
    cell = 10**6*(x-PAD)//W
    assert cell == 10**6*(x+PAD)//W
    return cell


def label(x, gap):
    if abs(x)-PAD > gap*W:
        return 1 if x > 0 else -1
    assert abs(x)+PAD < gap*W
    return 0


def replay():
    tests, controls, misses = [], [], []
    for j in (31, 35, 36, 40):
        base, q = fibonacci(j), phase(j)
        n = base+2
        w, s = angles(q+2*G)
        # cos²Q mixed with sin²Q by any sin²r in [0,1/16].
        limits = [w*w//W, (15*w*w+s*s)//(16*W)]
        low, high = min(limits)-5*W//(2*n), max(limits)+5*W//(2*n)
        bounds = (Q(".93")*W, Q("1.07")*W)
        assert all(abs(x-y) > PAD for x in [low, high] for y in bounds)
        gate = -1 if high < bounds[0] or low > bounds[1] else int(
            bounds[0] < low and high < bounds[1])
        if gate != -1:
            misses.append((j, "gate"))
        controls.append((j, n, floor(low), -floor(-high), gate))
        coeffs = polynomial(2*base)
        for m in (1, 2):
            n = m*base
            radius = Q(405000, 2*n)+Q(".02")
            for b in (0, 2, 8, 10):
                for l in range(3):
                    a, d, e = scores(n, m*q, b, l, coeffs)
                    calls = (label(-a, radius*Q(1755, 1000)),
                             label(-d, radius*Q(5, 3)), label(e, radius))
                    key = (j, m, b, l)
                    yes = 1 if m == 1 else -1
                    bright = yes if b == 0 or l == 2 else -1
                    raw = yes if b == 10 and j in (31, 35) else bright
                    if calls != (yes, raw, bright):
                        misses.append((key, calls))
                    tests.append((*key, n, len(coeffs), floor(a), floor(d), floor(e), *calls))
    return tests, controls, misses


def verify(name, header, expected):
    with (HERE/name).open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        got = [tuple(map(int, row)) for row in rows]
    assert len(got) == len(expected)
    for i, (a, b) in enumerate(zip(got, expected), 1):
        assert a == b, (name, i, a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 96 and len(controls) == 4
    verify("tests.csv", "j m b l n p score raw peak call linear bright", tests)
    verify("controls.csv", "j n low high gate", controls)
    if args.details:
        for idx, rule in enumerate(["six sites", "linear", "brightest pair"], -3):
            print(rule, "certified yes", sum(t[idx] > 0 for t in tests),
                  "unresolved", sum(t[idx] == 0 for t in tests))
        print("Forecast misses", misses)
    print("461 verified 96 examples and four gates")
