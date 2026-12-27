"""529. Read every pair, accept agreement on a triangle of stored heights."""
import csv
from decimal import Decimal as D, getcontext
from itertools import combinations
from math import floor
from pathlib import Path

getcontext().prec = 125
HERE = Path(__file__).resolve().parent
R, H = D("2.5"), 3000
GUARD = D("1e-52")


def atan(d):
    return sum(D((-1)**j)/((2*j+1)*d**(2*j+1)) for j in range(96))


PI = 16*atan(5)-4*atan(239)
T = PI*R/2
F = (-T/2).exp()


def pos(x):
    assert abs(x) > GUARD, x
    return x > 0


def cut(x):
    result = floor(x)
    assert pos(x-result) and pos(result+1-x)
    return result


def margins():
    K = D(4*10**7)
    a = 1/(4*K)
    root = D(6324)
    assert root < K.sqrt()
    lo, hi = D("19.98"), D("28.32")
    assert root*lo > 100000
    assert 3*(hi+H/root) < D("86.4")
    assert D("6.286")/root+PI*D("86.4")/(1-a) < 272
    t = D(".044")
    assert 272/root < t and T+t+2/K < 4
    assert PI/(1+a)-D("7.56")/(lo*K) > D("3.14")
    assert PI/(1-a)+D("7.56")/(lo*K) < D("3.144")
    assert D("3.14")*lo**2 > 1200 and D("3.144")*hi*(hi+2*H/root) < 2800
    assert 6*D("3.78")+272**2/(4*root*(1-a)) < 26
    assert 1600*PI+2*(400*PI)**2/(100000*(1-400*PI/100000**2)) < 6000
    assert 26*hi**3+6000 < 700000
    assert 1200*H/D("1.06")**2-1600*PI > 3000000
    assert 2*700000*D("1.00001")**3 < 3000000
    assert D("7.56")*(1+a)/(lo*D("3.14"))+t/4 < D(".14")
    assert (1+D(".4")/K)*D("3.78")/root+D(".14")*t+t*t/8 < D(".01")
    assert D(".059")-D(".0004")+D(".01")+D("1.18")*D(".14") < D(".236")
    assert F < D(".141")
    # .25/k^2 center displacement, 2/k^2 peak error and chosen timing offset
    assert D(".141")*(D("1.5")+D("2.125")/root)*R*R.sqrt() < 1
    assert D(".141")*R**2*D("1.001")*(PI/R*(129000+2)+2) < 10**7


def ripple(case, z):
    if not case:
        return D(0)
    sine = int(case < 3)
    x = (1+sine)*z/R
    assert abs(x) < 1
    term = total = x if sine else D(1)
    for j in range(2+sine, 120, 2):
        term *= -x*x/(j*(j-1))
        total += term
    return (D(".26") if sine else D(".2"))*(-1)**(case+sine+1)*total


def offset(i, m):
    return i*m+i*(i-1)*H//2


def stride(b):
    return cut(20*(PI/(1-b/F)).sqrt())


def infer(i, j, x, dx):
    # V decreases throughout the bounded search interval.
    slope = dx/(j-i)
    d = (i+j-1)*H//2

    def residual(s):
        return x-i*slope+i*j*H*slope/(2*(s+d))-800*PI/s**2

    lo = max(100000, -cut(-1200/slope))
    hi = cut(2800/slope)
    if hi < lo:
        return None
    while hi-lo > 1:
        s = (hi+lo)//2
        if pos(residual(s)):
            lo = s
        else:
            hi = s
    hits = [s for s in {lo, hi} if pos(700000-abs(residual(s))*s**3)]
    assert len(hits) <= 1
    return hits[0] if hits else None


def pair(i, j, b):
    if b[j] <= 0 or b[i] <= b[j]:
        return None
    x = -2*(b[i]/F).ln()
    dx = -2*(b[j]/b[i]).ln()
    assert pos(dx-D("1e-5"))
    if not i:
        if b[0] >= F:
            return None
        m = stride(b[0])
    else:
        m = infer(i, j, x, dx)
        if not m:
            return None
    r = (offset(j, m)-offset(i, m))*PI/dx
    near = cut(r*R+D(".317"))
    valid = []
    for n in range(max(10**8, near-1), near+2):
        gap = abs(r-n/R)
        angle = r*x/PI+D(n % 2)/2
        phase = PI*abs(angle-cut(angle+D(".5")))
        if pos(PI/4+D(".236")-phase-D("1.18")*gap) and pos(D(".4")-gap):
            valid.append((m, n))
    assert len(valid) <= 1
    return valid[0] if valid else None


def decode(b, clean=False):
    answers = {ij: pair(*ij, b) for ij in combinations(range(4), 2)}
    if clean:
        assert len(set(answers.values())) == 1
    votes = set()
    for triple in combinations(range(4), 3):
        ids = {answers[ij] for ij in combinations(triple, 2)}
        if None not in ids and len(ids) == 1:
            votes.update(ids)
    assert len(votes) == 1
    return votes.pop()


def sign_checks(n, case, L):
    # At T the previous high center is on or before the marker.
    assert PI*(L-2-D(n)/2) <= ripple(case, D(0))
    # The next center is at least .1/k after it.
    k = n/R
    assert pos(PI*(L-1-D(n)/2)-D(".1")-ripple(case, D(".1")/k))
    assert pos(D(".05")/k-2/k**2)


def tests():
    for n in (10**8, 10**8+1, 10**10, 10**10+1):
        k = n/R
        for case in range(5):
            L = n//2+2-int(case == 4 and n % 2 == 0)
            sign_checks(n, case, L)
            for sign in (-1, 1):
                m, b = 0, []
                for i in range(4):
                    z = PI*(L+offset(i, m)-D(n)/2)/k
                    x = z-ripple(case, z)/k+3*sign*(-1)**i/(k*k.sqrt())
                    b.append(F*(-x/2).exp())
                    assert pos(F-b[i]) and pos(4-T-z-3/k)
                    if i == 0:
                        m = stride(b[0])
                assert decode(b, clean=True) == (m, n)
                for index in range(4):
                    reports = b.copy()
                    reports[index] *= (-PI/(2*k)).exp()
                    answer = decode(reports)
                    assert answer == (m, n)
                    heights = tuple(cut(y*10**30) for y in reports)
                    yield (n, case, sign, index, m, *heights, *answer)


def controls():
    for n in (10**14, 10**16, 10**18, 10**20):
        anchor = F*(-PI*R/n).exp()
        costs = []
        for i in range(4):
            w = offset(i, 40000)+2
            b = F*(-PI*R*w/(2*n)).exp()
            both = []
            for N in (n, n+2):
                k = N/R
                A = F*(-PI*w/(2*k)).exp()
                both.append((abs(b-A)+2*A/k**2)*N*D(N).sqrt())
            assert pos(1-max(both))
            costs.append(-cut(-10**9*max(both)))
        yield n, cut(anchor*10**30), *costs


def save(name, cols, rows):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    margins()
    examples = list(tests())
    extra = list(controls())
    assert len(examples) == 160 and len(extra) == 4
    save("tests.csv", "n case sign index m b0 b1 b2 b3 wait answer", examples)
    save("controls.csv", "n anchor cost0 cost1 cost2 cost3", extra)
    print("529 no misses, maximum cost in billionths", max(max(r[2:]) for r in extra))
