"""Certify the phase-only separation bound and an obstructing cosine series."""

import csv
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**9
GRID = 10**55
ERROR = Q(35, 400000000)
# lambda, the 52 quadratic spline coefficients, then the 51 inner Q values.
# All these integers are in units of 10^-10.
CERTIFICATE = (
    7380569579, -9850308, -3409363, 29214641, 88048451, 173134681,
    284317265, 416396321, 500054397, 254998048, 20560848, -187738252,
    -370085109, -526641309, -657544310, -762907559, -842473061, -896653599,
    -925490765, -929002399, -907189242, -860040039, -787499848, -689500652,
    -565950565, -416733745, -241710284, -40716080, 186437324, 439962908,
    720098381, 1027106405, 1261356266, 1423041226, 1512286565, 1529149668,
    1473634100, 1345036818, 1143941075, 870184665, 523537325, 103700536,
    -389692724, -955194270, -1142375210, -793177246, -484981764, -248574340,
    -85525627, 4772014, 29633386, 36863766, 35434144, 549338,
    453891, -2904402, -12146786, -29895194, -58675196, -99507814,
    -144034684, -169711479, -172203205, -153861926, -117283271, -65046711,
    282022, 2029672, 85853873, 175096829, 267223802, 359701954,
    449998605, 535579421, 613905085, 682429300, 738596576, 779839839,
    803578022, 807213645, 788130379, 743690594, 671232885, 569734887,
    444808684, 303711899, 153689629, 1981000, 320317, -132975027,
    -246158108, -331961714, -383095614, -392239720, -352068639, -262854552,
    -157556677, -77555576, -27860932, -1780854, 7984225, 8597628,
    5928141, 2386100,
)
# Cosines at odd orders 1 through 23, in billionths.
PROFILE = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
           316385, 135028, -56896, -266555, 37618, 84503)


def abs_integral(power):
    # Bound the integral on [0,1] by integrating absolute Bernstein
    # coefficients on each cell of the depth-five dyadic subdivision.
    n = len(power)-1
    b = [sum(x*comb(j, i)/comb(n, i) for i, x in enumerate(power[:j+1]))
         for j in range(n+1)]
    common = lcm(*(x.denominator for x in b))
    cells = [[int(x*common) for x in b]]
    for _ in range(5):
        new = []
        for v in cells:
            left, right = [], []
            for j in range(n, -1, -1):
                left.append(v[0] << j)
                right.append(v[-1] << j)
                v = [x+y for x, y in zip(v, v[1:])]
            new.extend((left, right[::-1]))
        cells = new
    return Q(sum(abs(c) for v in cells for c in v), common*(n+1) << (5*n+5))


def dual():
    lam, *data = (Q(x, 10**10) for x in CERTIFICATE)
    assert 0 < lam < 1 and len(data) == 103
    knots = [-data[0]]+data[:52]+[-data[51]]
    q = [0]+data[52:]+[0]
    total = 20*(abs(data[0])+abs(data[51]))
    for j in range(52):
        l, m, r = knots[j:j+3]
        a, b, c = (l+m)/2, m-l, (l-2*m+r)/2
        u = 10*(q[j+1]-q[j])+a+b/2+c/3
        Qpoly = [Q(q[j]), (u-a)/10, -b/20, -c/30]
        assert sum(Qpoly) == q[j+1]
        Bpoly = [2*a-u, 2*b, 2*c]
        res = [3*x/64 for x in Bpoly]
        res[0] += (j < 30)-lam-200*c
        total += (abs(u)+abs_integral(Qpoly)+abs_integral(Bpoly)/64
                  +abs_integral(res))/10
    return lam, total


def squared_profile():
    # Differentiate exp(i lambda psi) and factor i^j at order j.
    # The Fourier coefficients of d=psi' are c_l/8 at both signs.
    freq = {s*(2*i+1): Q(c, 8*UNIT)
            for i, c in enumerate(PROFILE) for s in (-1, 1)}
    terms = {(0, 0): Q(1)}
    for j in range(1, 5):
        nxt = {}
        for (l, m), v in terms.items():
            nxt[l, m] = nxt.get((l, m), 0)+Q(2*m, 5)*v
            for r, w in freq.items():
                nxt[l+1, m+r] = nxt.get((l+1, m+r), 0)+v*w
        terms = {key: x for key, x in nxt.items() if x}
        for k in range(1, j+1):
            vec = {}
            for (l, m), v in terms.items():
                if l <= k:
                    vec[m] = vec.get(m, 0)+4*v*comb(k, l)/comb(j, l)
            cos = {}
            for i, a in vec.items():
                for m, b in vec.items():
                    r = abs(i-m)
                    cos[r] = cos.get(r, 0)+a*b
            # The squared norm is even in z=cos(theta). Use cos(2 theta).
            assert all(not x for r, x in cos.items() if r % 2)
            yield [cos.get(2*r, Q(0)) for r in range(max(cos)//2+1)]


def certify(series):
    # Chebyshev cosine T_j(2t-1) has Bernstein coefficients
    # (-1)^(j-i) C(2j,2i)/C(j,i). Elevate to the highest order.
    n = len(series)-1
    b = [Q(0)]*(n+1)
    for j, v in enumerate(series):
        for i in range(j+1):
            a = (-1)**(j-i)*comb(2*j, 2*i)*v
            for r in range(n-j+1):
                b[i+r] += a*comb(n-j, r)
    b = [v/comb(n, i) for i, v in enumerate(b)]
    den = lcm(*(v.denominator for v in b))
    pending = [([int(v*den) for v in b], 0)]
    while pending:
        row, level = pending.pop()
        if 10000*max(row) < 9999*(den << (level*n)):
            continue
        assert level < 18
        left, right = [], []
        for i in range(n, -1, -1):
            left.append(row[0] << i)
            right.append(row[-1] << i)
            row = [a+b for a, b in zip(row, row[1:])]
        pending.extend(((left, level+1), (right[::-1], level+1)))


def angle():
    def arc(n):
        return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(48))
    pi = (16*arc(5)-4*arc(239))*GRID//1
    beta = pi*(3*GRID-isqrt(5*GRID**2))//(2*GRID)
    # Both errors are < 6 units of the grid by alternating series.
    return Q(pi, GRID), Q(beta, GRID)


def trig(x):
    assert abs(x) < 32
    t = (x*GRID)//32
    c, s = a, b = GRID, t
    for j in range(2, 61, 2):
        a = -a*t*t//(GRID**2*j*(j-1))
        b = -b*t*t//(GRID**2*j*(j+1))
        c, s = c+a, s+b
    # |t/GRID|<1. The alternating tails are below 1/61!.
    # Each rounding costs one grid unit, enlarged at most e
    # through the series and by <3 per angle doubling.
    for _ in range(5):
        c, s = (c*c-s*s)//GRID, 2*c*s//GRID
    return Q(c, GRID), Q(s, GRID)


def nano(x):
    # Much wider than all trig, pi and square-root errors together.
    guard = Q(1, 10**36)
    y = (x-guard)*UNIT//1
    assert y == (x+guard)*UNIT//1
    return y


def tables():
    pi, beta = angle()
    T, L = 5*beta/2, 5*pi/2
    lam, total = dual()
    assert (pi-2*beta)*5/16+ERROR < beta/2-Q(".1")
    headers = ["centidegrees", "running_bound", "phase_bound", "margin", "guarantee"]
    with (HERE/"tests.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(headers)
        for deg in (6500, 6540, 6541, 6550, 6600, 7000):
            a = pi*deg/14400
            v = T+a
            assert 3 < v < L-Q("2.2") and a < T
            running = total+(1-lam)*(v-3)+lam*(L-v-Q("2.2"))
            phase = (T-a+running)/8
            margin = beta/2-ERROR-phase
            row = [deg, -nano(-running), -nano(-phase), nano(margin), int(margin > 0)]
            w.writerow(row)
            print("upper", *row)
    for series in squared_profile():
        certify(series)
    terms = []
    for i, x in enumerate(PROFILE):
        j = 2*i+1
        terms.append(Q(x, UNIT)*trig(j*beta)[1])
    # sin(jt) <= j sin(t) in absolute value on 0 <= t <= pi.
    assert terms[0]-sum((2*i+1)*abs(x) for i, x in enumerate(terms) if i) > Q(".5")
    with (HERE/"controls.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["centidegrees", "shift", "margin", "reject_true", "common_phase"])
        for deg in (0, 5500, 6000, 6300, 6400, 6424, 6425, 6500):
            t = pi*deg/36000
            shift = sum(Q(5, 8)*x*trig((2*i+1)*t)[0]/(2*i+1)
                        for i, x in enumerate(terms))
            margin = shift-beta/2-ERROR
            row = [deg, nano(shift), nano(margin), int(margin > 0), int(margin > 0)]
            w.writerow(row)
            print("example", *row)


if __name__ == "__main__":
    tables()
