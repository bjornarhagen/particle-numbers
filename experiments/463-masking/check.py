"""463 replay. Take squared moduli of polynomials with the requested roots."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 2**304
PAD = 2**160


def sqrt_floor(n):
    low, high = 0, 1 << ((n.bit_length()+1)//2)
    while high-low > 1:
        t = (low+high)//2
        if t*t > n:
            high = t
        else:
            low = t
    assert low**2 <= n < high**2
    return low


def atan(d):
    power = d
    value = 0
    for i in range(160):
        value += W//((2*i+1)*power)
        power *= -d*d
    assert power > W
    return value


def trig(gamma):
    assert 0 < gamma < 2*W and factorial(145) > W*2**145
    # Real and imaginary parts of the complex exponential.
    x, y = W, 0
    for j in range(144, 0, -1):
        x, y = W+(-gamma*y)//(j*W), gamma*x//(j*W)
    c, s = W, 0
    for _ in range(6):
        c, s = (x*c-y*s)//W, (x*s+y*c)//W
        yield abs(s)


def reciprocal_exp(gamma):
    x = 5*gamma//4
    assert 0 < x < 2*W and factorial(145) > W*2**146
    value = W
    for j in range(144, 0, -1):
        value = W+x*value//(j*W)
    return W*W//value


PI = 4*(atan(2)+atan(3))
BETA = (sqrt_floor(5*W**2)-W)//2
GAMMA = PI*(W-BETA)//W
A = reciprocal_exp(GAMMA)
B = W+5*(W-A)//16
C = 85*GAMMA//64-W-3*(W-A)//4
SINES = list(trig(GAMMA))

# Bounds in ticks of 1/W. Each arctangent costs <161 ticks including
# the tail, hence π and γ cost less than 2^11 each. In either Horner
# recurrence every step after j=1 contracts when read from low to
# high degree (for error propagation use the factors 2/j). Thus
# the 144 floors cost under 600 ticks in norm. Tails cost <1 tick.
# Allow a factor 8 for the input of the real exponential, one for
# the complex one, and one for reciprocal on [1,infinity). A,B,C
# cost <2^18. In six complex products the accumulated errors on
# sine cost <2^24 as each factor has length one.
#
# β costs <2 ticks and |β|<1. Its signed powers through 64 cost
# <200 ticks. With n<2^44 the error in p is under 2^60 ticks,
# the expression under the square root costs <2^66. The root
# argument exceeds .9. Allow 2^70 ticks in d. Each normalized
# coefficient length costs <2 ticks by integer root and division.
# All six sine magnitudes exceed 1/12, so inversion costs at most
# a factor 144 on their errors. The weights are <34 and |d|<2.
# A bound of 2^96 ticks thus suffices even before dividing costs
# by k>10^7. PAD protects every rounding and guard, including
# the bounded quadratics checked on the k² scale.


def constants():
    assert Q("3.14")*W < PI-PAD and PI+PAD < Q("3.142")*W
    assert Q(".222")*W < A-PAD and A+PAD < Q(".224")*W
    assert Q("1.242")*W < B-PAD and B+PAD < Q("1.244")*W
    assert PAD < C < W//64-PAD
    assert all((s-PAD)*2*j > W for j, s in enumerate(SINES, 1))
    q, c = Q(23, 10), Q(1, 64)
    assert q*q*(q/3+c)*(q+c) < 10
    assert (Q(13, 10)+c*c)*q*q < 7
    assert q*c/2+Q(17, 10**7) < 1
    assert 9*81001*200 < 8*20_000_000
    assert Q("2.23")**2 < 5 < Q("2.24")**2
    assert Q("3.14")*2/(5*Q("2.245")) > Q(".55")
    assert Q("3.142")*2/(5*Q("2.225")) < Q(".566")
    assert Q("2.264") < q and (Q("2.264")+c)**2+3*Q("1.244") < 9
    assert Q("1.1")**2 < Q("1.242") < Q("1.244") < Q("1.2")**2
    assert Q("2.264")-Q("1.1")+c < 2
    # Differentiate p'=iψ'p with all four derivative caps 1/16.
    p = [Q(1)]
    for r in range(4):
        p.append(sum(comb(r, j)*p[j] for j in range(r+1))/16)
    assert max(p[1:]) < Q(1, 4)
    assert Q(2, 1)/(Q("2.24")+Q(".5")) > Q(1, 2)


def pair(j):
    a, b = 0, 1
    for digit in bin(j)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if digit == "1":
            a, b = b, a+b
    assert b < 2*a < a+b
    assert 10**7 < 2*a//5 and a < 2**44
    e = W
    for _ in range(j):
        e = -e*BETA//W
    p = (2*a*e*PI)//(5*W)
    assert Q(".55")*W < abs(p)-PAD and abs(p)+PAD < Q(".566")*W
    # Solve the matching quadratic, picking the branch that stays
    # on the same side of the corrected return.
    larger = (B-(4*p-C)**2//W)//4
    goal = sqrt_floor((B-larger)*W)
    direction = 1 if j % 2 == 0 else -1
    d = C+direction*goal-p
    assert 0 < abs(d)-PAD and abs(d)+PAD < 2*W
    assert abs(d+p)+PAD < Q("2.3")*W
    assert abs(B-(p+d-C)**2//W-larger) < 10
    flat = C+direction*sqrt_floor(B*W)
    assert max(abs(flat-p), abs(flat-4*p))+PAD < 2*W
    k = Q(2*a, 5)
    assert k >= 128*6**6
    assert -Q("1.4")*W < larger-(Q(81001, 8)/k)*W-PAD
    assert larger+(Q(81001, 8)/k)*W+PAD < 0
    assert B-(p-C)**2//W-(81001/k)*W > PAD
    assert Q("2.55")-Q("2.566")**3/(6*k*k) > Q("2.54")
    assert Q("1.244")-(Q("2.54")-Q(1, 64))**2+Q(1, 4096)+Q(1, 256)+81000/k < Q("-3.5")
    return a, d


def gaussian(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def norm(z):
    return z[0]*z[0]+z[1]*z[1]


def masks(m, b):
    # Each factor is (v-iu)z-(v+iu). Its squared modulus divided
    # by 2(v²+u²) is exactly the desired real factor on the circle.
    sites = [((0, 1), (r, 1), (r, 1024))[b] for r in range(1, m+1)]
    g = [(1, 0)]
    scale = 1
    for u, v in sites:
        h = [(0, 0)]*(len(g)+1)
        for j, z in enumerate(g):
            for i, w in [(j, (-v, -u)), (j+1, (v, -u))]:
                x, y = gaussian(z, w)
                h[i] = h[i][0]+x, h[i][1]+y
        scale *= 2*(v*v+u*u)
        g = h
    den = sum(norm(z) for z in g)
    assert den > 0
    masks = []
    for l in range(1, m+1):
        terms = [gaussian(z, (x, -y)) for z, (x, y) in zip(g[l:], g)]
        numerator = -sum(t[0] for t in terms), -sum(t[1] for t in terms)
        assert norm(numerator) <= den**2
        masks.append(numerator)
    for u, v in sites:
        z = v*v-u*u, 2*v*u
        radius = v*v+u*u
        assert norm(z) == radius*radius
        # Clear the common denominator and check twice the real
        # part of the positive-frequency sum at each site.
        power, total = (1, 0), 0
        for a in masks:
            power = gaussian(power, z)
            total = total*radius+2*gaussian(a, power)[0]
        assert total == den*radius**m
    mass = Q(2*sum(norm(z) for z in masks), den**2)
    lengths = [sqrt_floor(norm(z)*W**2)//den for z in masks]
    return Q(den, scale), mass, lengths


def floor(value):
    lo, hi = value-PAD, value+PAD
    a, b = lo*10**12//W, hi*10**12//W
    assert a == b
    return a


def sites(n):
    if 2*n < 5*20_000_000:
        return 0
    r = n//320
    m = 0
    for i in range(r.bit_length(), -1, -1):
        t = m+2**i
        if t**6 <= r:
            m = t
    assert 320*m**6 <= n < 320*(m+1)**6
    return m


def replay():
    tests, controls, misses = [], [], []
    for j, forecast in zip([38, 39, 40, 48, 64], [0, 7, 8, 15, 56]):
        n, d = pair(j)
        g = Q(9*81001*5, 16*n)
        grid = 5*W**2//(n*SINES[5])
        m = sites(n)
        if m != forecast or (g < Q(1, 200)) != (j != 38):
            misses.append((j, m, g))
        if grid-PAD > W*Q(".000001"):
            misses.append((j, "grid"))
        else:
            assert grid+PAD < W*Q(".000001")
        gap = (g.numerator*10**12+g.denominator-1)//g.denominator
        controls.append((j, n, m, floor(d), gap, -floor(-grid)))
        if j == 39:
            for count in range(1, 7):
                for b in range(3):
                    avg, mass, mags = masks(count, b)
                    total = sum(Q(a, s)*max(1, Q(2*l, 5)**4)
                                for l, (a, s) in enumerate(zip(mags, SINES), 1))
                    price = 5*abs(d)*total/n
                    assert price+PAD < Q(20*count**6, n)*W
                    if price-PAD > W//1000:
                        misses.append((count, b, "cost"))
                    else:
                        assert price+PAD < W//1000
                    tests.append((count, b, avg.numerator, avg.denominator,
                                  mass.numerator, mass.denominator, -floor(-price)))
    return tests, controls, misses


def verify(name, header, records):
    with (HERE/name).open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        saved = [tuple(map(int, row)) for row in rows]
    assert len(records) == len(saved)
    for i, (a, b) in enumerate(zip(records, saved), 1):
        assert a == b, (name, i, a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    constants()
    tests, controls, misses = replay()
    assert len(tests) == 18 and len(controls) == 5
    verify("tests.csv", "m b mean_num mean_den power_num power_den cost", tests)
    verify("controls.csv", "j n sites d gap grid", controls)
    if options.details:
        print("Allowed site counts", [r[2] for r in controls])
        print("Largest derivative bound in 10^-12 units", max(r[-1] for r in tests))
        print("Forecast misses", misses)
    print("463 verified 18 masks and five count pairs")
