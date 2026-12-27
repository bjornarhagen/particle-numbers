"""Verify every reading and inverse bracket by real trigonometric products."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEN = 1 << 320
ERR = Q(1, 10**44)


def bounds():
    C, L, B, T = Q(17, 16), Q("2.1"), Q(".45"), Q(".1")
    disk = Q("1.01")
    assert disk**2 < C and 4*C**3/27/Q(".95") < B**2
    assert C < L and 3*disk**2-C < L
    assert 1+Q(1, 225) < Q("1.003")**2
    yerr = Q(1, 4)+T/6+B/2
    assert yerr < Q(".492")
    assert Q("1.003")+yerr*T**2 < disk
    assert L*yerr*T**3/3 < Q(".000345")
    h1, h2 = 1+T/2, 1+T/3
    g0 = B*T
    g1 = (B+L*h1)*T**2/2
    g2 = (B+2*L*h1+L*h2+6*disk*h1**2)*T**3/3
    assert g0 == Q(".045") and g1 < Q(".0133") and g2 < Q(".005")
    assert g0**2 < Q(".0461")**2*(1-g0)
    assert 1+Q(".15")**2 < (Q("1.06")-g0)**2
    assert (1-g1)**2 > Q("1.06")*g2
    for p, limit in [(Q(".15"), Q(".088")), (Q(".25"), Q(".18"))]:
        assert p**2 > (1+p*p)*(limit+Q(".0461")+Q(".0133"))**2
    cost = Q(".000845")
    allowance = cost/Q(".088")+Q(".00001")
    assert allowance < Q(".00962")
    assert Q(".185")+Q(".0025")+allowance < Q(".2")
    assert Q(".131")+Q(".0025")+allowance < Q(".144")
    assert Q(".25")+cost/Q(".18")+Q(".00001") < Q(".256")
    assert Q(".000345")+Q(".0001")+Q(1, 10**9) < Q(".0005")


def arc(n):
    # atan(1/2)+atan(1/3)=pi/4 by angle addition.
    assert n**361 > DEN
    return sum(Q((-1)**j, n**(2*j+1)*(2*j+1)) for j in range(180))


PI = (4*(arc(2)+arc(3))*DEN)//1
DECAY = sum(Q((-1)**j, 20**j*factorial(j)) for j in range(65))


def trig(angle):
    # Period error below 18 grid units by the alternating series.
    # At most 1e18 periods removed. The angle error is < 1e-74.
    assert 0 < angle < 10**18
    x = (angle*DEN//1+PI) % (2*PI)-PI
    a, b = c, s = DEN, x
    # Taylor for cosine and sine. Each step rounds by <1 unit
    # and its effect on the sum is at most exp(4) units. The
    # two remainders are under 4^141/141!. DECAY has error
    # below 1/(20^65*65!). In each case the error is <1e-68.
    for j in range(2, 141, 2):
        a = (-a*x*x)//(DEN*DEN*j*(j-1))
        b = (-b*x*x)//(DEN*DEN*j*(j+1))
        c, s = c+a, s+b
    return Q(c, DEN), Q(s, DEN)


def integrals(freq, a):
    # Integrate exp(-as) times cosine and sine by parts.
    c, s = trig(freq/10)
    if a:
        c, s = c*DECAY, s*DECAY
    den = a*a+freq*freq
    return (a*(1-c)+freq*s)/den, (freq*(1-c)-a*s)/den


@lru_cache(None)
def estimate(p):
    assert Q(".15") <= p <= 5*10**17
    a = 1/p
    c, s = integrals(2*p, 0)
    half = Q(1, 2)
    x = Q(17, 32)*(Q(".1")+c-a*s)-1
    y = p-Q(17, 32)*(s-a*(Q(".1")-c))
    j0 = 2*(1-DECAY)
    c2, s2 = integrals(2*p, half)
    c4, s4 = integrals(4*p, half)
    # The five entries represent the integrals of A times
    # cos^4, cos^3 sin, cos^2 sin^2, cos sin^3 and sin^4.
    v = [(3*j0+4*c2+c4)/8, (2*s2+s4)/8, (j0-c4)/8,
         (2*s2-s4)/8, (3*j0-4*c2+c4)/8]
    w = [1, -3*a, 3*a*a, -a**3]
    x -= sum(z*e for z, e in zip(w, v))
    y += sum(z*e for z, e in zip(w, v[1:]))
    # Frequency >= .3. Each weighted integral above has error
    # below 1e-66 by the endpoint error and division by a length
    # >= .3. The cubic weights sum in absolute value to <500.
    # Thus the squared answer has error < ERR even at p=5e17.
    return x*x+y*y


def shape(n, tag, sites):
    k = Q(n*2, 5)
    if tag == "opposite":
        assert k+Q(1, 5) == Q((n+1)*2, 5)-Q(1, 5)
        return [k+Q(1, 5)]*2
    if tag == "zero_one":
        assert Q(".249") == Q(".4")-Q(".151")
        return [Q(".249")]*3
    if tag == "pure":
        return [k]*sites
    order = 2 if tag[1:] == "two" else 3
    mag = Q(".26" if order == 2 else ".1")
    coeff = (1 if tag.startswith("+") else -1)*mag*order*Q(2, 5)
    cos = {0: 1, 1: Q(-1, 2) if sites == 3 else 0,
           2: Q(-1, 2) if sites == 3 else -1, 3: 0}
    return [abs(k+coeff*cos[j*order % sites]) for j in range(sites)]


def cases(tests):
    pos = [1, 2, 5, 13, 34, 144, 1597, 10**6, 10**12, 10**18]
    if tests:
        grid, counts = 3, pos
        tags = ["pure", "+two", "-two", "+three", "-three"]
    else:
        grid, counts = 4, [0, 1, 5, 10**12]
        tags = ["+two", "-two"]
    for n in counts:
        for tag in tags:
            for b in range(-100000, 100001, 100000):
                yield n, "", grid, tag, b
    if not tests:
        for n in pos:
            yield n, str(n+1), 2, "opposite", 0
        yield 0, "1", 3, "zero_one", 0


def score(mean, count):
    if count == 4 and mean < Q(".256"):
        return 0
    return (5*mean+1)//2


def replay(tests, verbose):
    path = HERE/("tests.csv" if tests else "controls.csv")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    spec = list(cases(tests))
    assert len(rows) == len(spec) == (150 if tests else 35)
    misses = 0
    for row, (n, other, sites, tag, bias) in zip(rows, spec):
        assert len(row) == 15
        assert (int(row["n"]), row["other"], int(row["sites"]),
                row["profile"], int(row["bias_nano"])) == (n, other, sites, tag, bias)
        qq = []
        for i, p in enumerate(shape(n, tag, sites)):
            r = int(row["r"+str(i)])
            q = Q(int(row["q"+str(i)]), 10**6)
            qq.append(q)
            y = estimate(p)
            assert Q(r-bias, 10**9)**2+ERR < y < Q(r-bias+1, 10**9)**2-ERR
            assert estimate(q)+ERR < Q(r, 10**9)**2 < estimate(q+Q(1, 10**6))-ERR
        for i in range(sites, 4):
            assert row["q"+str(i)] == row["r"+str(i)] == ""
        mean = sum(qq)/sites
        first, answer = score(qq[0], sites), score(mean, sites)
        assert (first, answer) == (int(row["first"]), int(row["answer"]))
        if other:
            assert len(set(qq)) == 1 and answer in (n, int(other))
        else:
            assert answer == n
        if tests:
            assert (first != n) == (tag in ("+two", "-two"))
            misses += int(first != n)
        if verbose:
            print(n, tag, bias, "first", first, "mean", answer)
    if tests:
        assert misses == 60
    print("499", path.name, len(rows), "rows checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    bounds()
    replay(True, args.details)
    replay(False, args.details)
