"""458. Check proof constants and the dyadic cell containing each node."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 10**64
SLACK = 10**20
FAILED = []


def certify():
    den = factorial(24)
    assert sum(18**j*(den//factorial(2*j)) for j in range(12))+2*18**12 < 35*den
    assert 2*18 < 25*26 and 8*1061**2 > 9*1000**2
    r = F(101, 100)
    lips = F(61, 10)
    ripple = F(1, 4)
    assert max(F(17, 16), 3*r*r-F(17, 16)) <= 2 and 6*r <= lips
    assert 2*2+3*6*F(5, 4)*ripple+6*ripple**2 <= 10
    assert 2+6*F(5, 4)+6 <= 16
    assert 6+12+3*6*F(5, 4)+6*ripple <= 43
    assert 1+F(3, 10)+F(51, 16)+F(9, 10) <= F(11, 2)
    assert 1+F(3, 2)+6+F(36, 5) <= 16
    assert F(5, 4)+F(12, 5)+12+18 <= 34
    assert 1+F(18, 5)+48+F(387, 5) <= 130
    # Use the unrounded intermediate Volterra coefficients.
    t = F(1061, 1000)
    h = F(175, 2)
    e = F(11, 2)
    e1 = 16+t*lips*e
    assert e1 < 52 and 1+52*h/10**6 < F(201, 200)
    assert F(11, 7)*52 < 82 and 1+82*h/10**6 < r
    h1 = F(401, 200)
    l2 = e*(F(5, 4)*lips+6*ripple)+lips*h1*ripple*52
    assert l2 < 211 and 34+t*211 < 260
    lp = lips*(r*260+e+F(5, 4)*82+52*h1)+6*e*(1+r*F(5, 4))
    assert lp < 3000 and 130+t*3000 < 3320
    assert (1+r)*e*h < 1000
    assert 2*h*(r*260+e*F(5, 4)+52*h1*ripple) < 52000
    assert 2*h*(3580*r+e+F(5, 4)*82+52*h1) < 680000
    assert 39**2*875**2 + 804**2*100**2 < 100**2*875**2
    assert F(19, 20)*F(796, 1000)*F(81, 100)*F(14, 11) > F(77, 100)
    assert F(39, 100)*F(9, 10)*F(7, 8)*F(7, 11) > F(182, 1000)
    assert 9*3*16 > 400 and 9*27*10**6 > 200


def beta():
    lo, hi = 2*S, 3*S
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid*mid <= 5*S*S:
            lo = mid
        else:
            hi = mid
    return (lo-S)//2


def inverse_tangent(d):
    assert d**241 > S
    return sum((-1)**j*(S//((2*j+1)*d**(2*j+1))) for j in range(120))


P = 4*(inverse_tangent(2)+inverse_tangent(3))
G = beta()


def carrier(j, delta):
    # P costs <1000 integer ticks. G costs <2, and the recurrence for
    # G^j propagates <150. Divide the reduced argument by eight before
    # expanding. The alternating first neglected terms cost <1 tick
    # and the recurrence floors cost under 45² in either component.
    # Each final doubling costs at most ten times the previous error
    # while approximations have magnitude ≤2. SLACK covers three such
    # doublings plus all input errors.
    assert 3*S+SLACK < P and 7*(P+SLACK) < 22*S and factorial(90) > S
    power = S
    for _ in range(j):
        power = power*G//S
    turn = (delta*(S-G)+(-1)**j*power+S//2) % S-S//2
    x = P*turn//(4*S)
    assert abs(x) < S
    a = c = S
    b = h = x
    for t in range(2, 90, 2):
        a = -a*x*x//(t*(t-1)*S*S)
        b = -b*x*x//(t*(t+1)*S*S)
        c += a
        h += b
    for _ in range(3):
        assert max(abs(c), abs(h)) <= 2*S
        c, h = (c*c-h*h)//S, 2*h*c//S
    if abs(c) > 9*S//10:
        assert F(7, 16)*(abs(c)-SLACK) > F(402, 1000)*S
        branch = 1 if c > 0 else -1
    else:
        assert (abs(c)+SLACK)*5 < 4*S-2*S//100
        assert (abs(h)-SLACK)*100 > 39*S
        branch = 0
    return floor12(c), floor12(h), branch


def floor12(value):
    assert (value-SLACK)//10**52 == (value+SLACK)//10**52
    return (value-SLACK)//10**52


def certify_cells(branch, q, b, u, v):
    N = 1 << q
    period = 4*N
    ripple = F(1, 2**b)
    error = ripple**2/(1024*N)
    assert error <= ripple**2/(64*N)
    # Angle in units of π/(4N). The node is defined modulo π.
    node = (F(period, 2)-F(period*u, v)) % period
    span = period//2 if branch else period
    probes = [0]
    found = False
    for scale in range(q+2):
        last = probes[-1]
        gap = (last-node) % span
        gap = min(gap, span-gap)
        if not gap:
            found = True
            break
        # Every signed step agrees with the exact side of the
        # current dyadic cell. The starting S test uses both axes.
        lower = gap*3/period
        if branch:
            assert lower*ripple**2 > 64*error
        else:
            assert lower*ripple > 32*error
        if scale == q+(not branch):
            break
        width = span >> scale
        left = (node//width)*width
        assert left < node < left+width
        probes.append(left+width//2)
    if found:
        if branch:
            assert F(9*27, 100*64)*ripple**2 > 2*error
            assert node in (last % period, (last+period//2) % period)
        else:
            assert node == last
        assert node.denominator == 1
        angle = int(node) % period
    else:
        assert len(probes)-1 == q+(not branch)
        angle = (2*(node//2)+1) % period
    reads = (2+4*len(probes)+4*int(found)) if branch else 2*len(probes)
    diff = abs(node-angle)
    miss = min(diff, period-diff)
    assert 22*miss*N < 7*period and (miss*v).denominator == 1
    assert reads <= 10+4*q
    return len(probes)-1, reads, angle, int(miss*v)


def load(file, columns):
    with (BASE/file).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        return [tuple(map(int, row)) for row in reader]


def counts(j):
    if not j:
        return 0, 1
    x, y = counts(j//2)
    a, b = x*(2*y-x), x*x+y*y
    return (b, a+b) if j % 2 else (a, b)


def audit(details):
    certify()
    checks, trials = [], []
    for j in (31, 48):
        base, _ = counts(j)
        for offset in (0, 2, 4):
            n = base+offset
            q = (n-1).bit_length()
            assert q == (21 if j == 31 else 33) and n >= 10**6
            c, h, branch = carrier(j, offset)
            checks.append((j, offset, n, q, c, h, branch))
            if branch != 1-offset//2:
                FAILED.append((n, "branch"))
            for b in (3, 8):
                for u, v in [(0, 1), (1, 2), (1, 8), (1, 3), (2, 7), (10, 11)]:
                    result = certify_cells(branch, q, b, u, v)
                    trials.append((n, b, u, v, branch, *result))
                    if v in (1, 2, 8):
                        if result[3] != 0:
                            FAILED.append((n, b, u, "exact"))
                    else:
                        if result[0] != q+int(branch == 0):
                            FAILED.append((n, b, v, "early"))
                        if result[3] != (3 if j == 31 and v == 11 else 1):
                            FAILED.append((n, b, v, "error"))
    assert checks == load("controls.csv", "j l n q C H branch")
    assert trials == load("tests.csv", "n b u v branch steps reads angle error")
    if details:
        for row in checks:
            print("458 branch", *row)
        print("458 reading costs", sorted({row[6] for row in trials}))
    print("458 verified", len(checks), "carrier phases and", len(trials), "paths")
    print("Forecast misses", len(FAILED), FAILED)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
