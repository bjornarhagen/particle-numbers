"""Check the margins, reconstruct both heights and bracket the wave centers."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 1 << 490
ERR = Q(1, 10**76)
R = Q(5, 2)
BASE = (10000000002, 10**12, 10**16, 10**18)
COEFF = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
         316385, 135028, -56896, -266555, 37618, 84503)
SINES = {2*i+1: Q((-1)**i*c, (2*i+1)*1600000000) for i, c in enumerate(COEFF)}
TOP = sum(SINES.values())


def arc(n):
    return sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(255))


def constants():
    # atan(1/2)+atan(1/3)=pi/4. F obtained by reciprocal exponential.
    pi = Q((4*(arc(2)+arc(3))*GRID)//1, GRID)
    time = 5*pi/4
    part = total = GRID
    for j in range(1, 165):
        part = (time*part)//(2*j)
        total += part
    assert factorial(165) > GRID*2**165*8
    # < 165 exp(2) rounding units. All primitive constants below
    # err by <10^-140 and dividing by spacing costs <10^39 in
    # error amplification. Use a 10^-76 guard at every cut.
    return pi, time, Q(GRID, total)


PI, T, F = constants()


def kappa(t, A):
    return Q(9, 4)-Q(11, 16)*A-Q(17, 64)*t


def margins():
    assert Q(".826") < TOP < Q(".827")
    a = Q(1, 8)
    assert 2*(a/4-(Q(1, 4)**4-a**4)/4) < Q(".486")*a
    assert Q(4, 9)*a**3 > Q(".486")*(Q(".011")+2*a*a)**2
    assert 4*(Q(".5")-a) < T-2
    assert 4*a < 4*Q(".486")
    assert T/4-2*Q(".3046")**2-Q(".010999") < PI/4-ERR
    assert R*Q(".7908") < 2
    assert Q(".140365") < F < Q(".14037")
    k = 4*10**9
    assert F*(1-Q("3.7")/k) > Q(".14036")
    assert T+Q("7.4")/k < 4
    assert Q("2.1")*16 < 36
    assert sum(Q(6**i, factorial(i)) for i in range(40))+1 < 419
    assert Q("2.02")*(593*210+1)+5 < 252000
    assert Q(252005, k)+Q(".016")/Q(".14036") < Q(".1141")
    assert Q(".1141")+Q(40, k) < Q(".11415")
    assert PI*k/(2*(k+Q(".25")))-Q(".2283")/k > Q("1.5707")
    assert Q(".2283")*PI/(2*Q("1.5707")**2)+Q("5.71")/(4*k) < Q(".1454")
    assert (3+Q("1.83")*Q(".2283"))/Q("1.5707") < Q("2.2")
    assert Q("2.2")*PI/k+Q(20, k*k) < Q(".000001")
    assert Q(".141")*Q(".1131") < Q(".016")
    assert Q("1.001")*252005+22 < Q(".0001")*k


def cut(v, digits):
    factor = 10**digits
    lo = ((v-ERR)*factor)//1
    assert lo == ((v+ERR)*factor)//1
    return lo


def positive(q):
    assert abs(q) > ERR
    return q > 0


def center(n, j, scale, even):
    """Enclose y=k(T-t_j) by evaluating the center equation near T.

    With even coefficient e the second harmonic is e sin(2 theta).
    Odd harmonics at this time have cosine variation about their maximum.
    """
    k = n/R
    x = PI*(Q(n, 2)-j)
    y = (x+scale*TOP)/(1-2*even/(R*k))
    assert abs(y) < Q("3.15")
    assert abs(scale) <= 1 and abs(even) <= Q(".26")
    for direction in (-1, 1):
        z = y+2*direction/(k*k)
        t = z/(k*R)
        # At T-z/k, sin(2 theta)=sin(2t) and each odd sine
        # contributes its signed coefficient times cos(order*t).
        shift = even*(2*t-(2*t)**3/6)
        shift += scale*sum(v*(1-(i*t)**2/2) for i, v in SINES.items())
        # Remainders <= 2*(30/k)^4/24 since total amplitude < 2.
        assert sum(abs(c) for c in SINES.values())+abs(even) < 2
        assert abs(23*t) < 30/k
        assert direction*(z-x-shift) > 100000/k**4+ERR
    a = y/(2*k)
    expo = 1+a+a*a/2+a**3/6
    # Bounding the truncated exponential by its next term times 2
    # costs < 1/k^4. The enclosed shift changes a by at most 1/k^3.
    value = expo*(1+kappa(T-2*a, F*expo)/(k*k))
    # Additional error <= 10/k^3 on top of the 252005/k^3
    # relative error in (6). Use A_j/F < 1.001.
    return value, 253000/k**3


def check_wave(n, j, vals, scale, even, budget):
    assert positive(vals[0]) and positive(-vals[1])
    for i, delta in enumerate(vals):
        expected, radius = center(n, j+i, scale, even)
        cost = F*(abs(1+delta-expected)+radius)*n*n
        assert positive(budget-cost)


def prediction(n, typ, b):
    k = n/R
    scale = (0, 0, 0, 1, -1)[typ]
    even = Q((0, 26, -26, 0, 0)[typ], 100)
    j = n//2
    Y = PI*(Q(n, 2)-j)+scale*TOP
    if Y < 0:
        Y += PI
        j -= 1
    vals = []
    for signed_bias in (b, -b):
        correction = kappa(T, F)+Y*even/R+Q(113*signed_bias, 1000)
        vals.append((Y*(4*k+Y)/8+correction)/(k*k))
        Y -= PI
    check_wave(n, j, vals, scale, even, Q(".1"))
    return j, vals


def decode(n, vals):
    a, b = vals
    size = (a-b)*(2-a-b)
    assert size > Q(1, 10**18)
    r = PI/size
    phase = a*(2-a)/size
    gap = r*R-n
    assert abs(gap) < Q(".99")
    all_hits, accepted = [], []
    for cand in (n-1, n, n+1):
        drift = abs(2*Q(cand, 5)-r)
        if cand < 10**10 or not positive(Q(".3954")-drift):
            continue
        err = PI*min(abs(phase-Q(cand % 2, 2)-j) for j in range(-2, 3))
        all_hits.append((err, cand))
        bound = T/4-Q(".010999")-2*max(Q(".25"), drift+Q(".1046"))**2
        if positive(bound-err):
            accepted.append(cand)
    assert accepted == [n]
    assert len(all_hits) in (1, 2)
    if len(all_hits) == 2:
        assert abs(all_hits[0][0]-all_hits[1][0]) > ERR
    return (cut(gap, 9), all_hits[0][1], all_hits[-1][1], accepted[0],
            cut(R*r+Q(1, 2), 0), min(all_hits)[1])


def cases():
    rounded = phase = 0
    for base in BASE:
        for n in range(base, base+2):
            for i in range(5):
                for noise in range(-1, 2):
                    j, vals = prediction(n, i, noise)
                    answer = decode(n, vals)
                    bad = answer[-2] != n
                    fail = answer[-1] != n
                    assert not bad or i in (1, 2)
                    assert fail == bool(noise and i in (3, 4))
                    rounded += bad
                    phase += fail
                    yield (n, i, noise, j, *(cut(F*(1+x), 44) for x in vals), *answer)
    assert (rounded, phase) == (32, 32)


def controls():
    for n in BASE:
        k = n/R
        vals = []
        for x in (PI/4, -3*PI/4):
            vals.append(x/(2*k)+(kappa(T, F)+x*x/8-x/10)/(k*k))
        bounds = []
        for s in (0, 1):
            scale = (1-2*s)*(PI/4+PI/(20*k))/TOP
            check_wave(n+s, n//2, vals, scale, Q(0), Q(".14"))
            bound = (R+s/k)**2*F*(PI/20+Q(".0001"))
            assert Q(".137") < bound < Q(".139")
            bounds.append(-cut(-bound, 9))
        yield (n, *(cut(F*(1+x), 44) for x in vals), *bounds, 1, 1)


def verify(filename, header, expected, count, detail):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(expected) == len(rows) == count
    for calc, row in zip(expected, rows):
        assert calc == row, (calc, row)
        if detail:
            print(filename, *row)
    print("510", filename, count, "rows and wave bounds checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case b j h l spacing first last answer rounding phase",
           list(cases()), 120, args.details)
    verify("controls.csv", "n h l cost0 cost1 admits0 admits1",
           list(controls()), 4, args.details)
