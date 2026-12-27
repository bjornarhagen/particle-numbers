"""524. Encode a middle peak and decode from its label and two endpoints."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 10**130
EPS = Q(1, 10**55)
R = Q("2.5")
PAIRS = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))
SIGNS = ((-1, 1, -1), (1, -1, 1), (-1, 1, 1), (1, -1, -1))


def arc(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(106))


def exp(x):
    assert abs(x) < 2
    a = (S*x)//1
    y = S
    for i in range(160, 0, -1):
        y = S+a*y//(S*i)
    return Q(y, S)


def small_log(x):
    z = ((x-1)*S)//(x+1)
    assert 3*abs(z) <= S+3
    y = 0
    for i in range(299, 0, -2):
        y = S//i+z*z*y//(S*S)
    return Q(2*z*y, S*S)


LOG_TWO = small_log(Q(2))


def log(x):
    assert Q(".5") < x < 2**30
    i = 0
    while x > 2:
        x /= 2
        i += 1
    return small_log(x)+i*LOG_TWO


P = Q(((16*arc(5)-4*arc(239))*S)//1, S)
T = R*P/2
F = exp(-T/2)


def cell(x, places):
    k = ((x-EPS)*10**places)//1
    assert k == ((x+EPS)*10**places)//1, "open rounding"
    return k


def settings(b):
    z = 400*P/(1-b/F)
    m = isqrt(z//1)
    assert m*m+EPS < z < (m+1)**2-EPS
    return m, m//3


def constant_checks():
    assert 20*S < 5**213 and S*2**161 < factorial(161) and 4*S < 3**301
    assert Q("19.8")*2000/3 >= 13200
    L = Q(2, 3)+Q(".0013")
    assert 4*(Q(".0013")+L**2/(2*(13200-L))) < Q(".006")
    assert 2*Q(".506") < Q(6, 5) < Q(4, 3)
    for c, modulus in ((Q(18, 5), 6), (Q(4), 4)):
        for i in range(-2, 3):
            for j in range(i+1, 3):
                diff = c*(j-i)/3
                gap = min(diff % modulus, -diff % modulus)
                if modulus == 4 and (j-i) % 3 == 0:
                    assert gap == 0
                else:
                    assert gap >= Q("1.2")
    # Controls. At p=178 and larger, the phase fits the 520 box.
    p = 178
    m = 639*p//2
    k = p*(m-1)/R
    assert k >= 4000000
    low = Q(640, 639)*(1-Q(1, m))/(1+Q(1, 2*m))**2
    z = 400*P/m**2
    assert P*(low-1)-EPS > Q(".0045")
    assert P*(Q(640, 639)/(1-z)-1)+EPS < Q(".0051")
    assert Q(".0051")+8/k < Q(".0052")
    assert (m-1)*P-EPS > 120000
    assert Q("4.72")/k+P*R/p+EPS < Q(".045")
    assert Q(".0045")-Q("9.18")/k > Q(".004")


def count(x0, x2, w):
    r = P*w/(x2-x0)
    vals = []
    center = (r*R)//1
    for n in range(max(10**7, center-1), center+3):
        d = abs(r-n/R)
        assert abs(d-Q(".382")) > EPS
        if d > Q(".382"):
            continue
        u = max(0, d-Q(".132"))
        t = T/4-2*(Q(".25")+u)**2+Q(".002")
        phase = (r*x0+P*(n % 2)/2) % P
        margin = t-min(phase, P-phase)
        assert abs(margin) > EPS
        if margin > 0:
            vals.append(n)
    return vals[0] if len(vals) == 1 else 0


def encode(x0, x1, q, c, modulus):
    a = c*q*log((x1-x0)/x0)
    return cell(a, 0) % modulus


def decode(x0, x2, m, q, c, modulus, label):
    b = c*q*log(q*(x2-x0)/(m*x0))
    choices = range(-2, 3) if modulus == 6 else range(-1, 2)
    scores = []
    for z in choices:
        v = (label+Q(1, 2)-b-c*z/3) % modulus
        scores.append((min(v, modulus-v), z))
    scores.sort()
    dist, z = scores[0]
    assert dist+EPS < Q(".506") and scores[1][0]-dist > EPS
    error = (1-z) % 3-1
    return z, count(x0, x2, m+error)


def tests(misses):
    for n in (10**7, 10**7+1, 14930352, 24157817, 10**10):
        k = n/R
        j = n//2+2
        noise = Q(S, n*isqrt(n*S*S))
        def center(i):
            return F*exp(-P*(2*i-n)/(4*k))
        def report(i, sign):
            level = center(i)
            assert T+P*(2*i-n+1)/(2*k)+EPS < 4
            assert Q(".9")*noise+2*level/k**2+EPS < noise
            return level+sign*Q(".9")*noise
        assert center(j-2) >= F and center(j-1)*(1+2/k**2)+EPS < F
        for e1, e2 in PAIRS:
            for case, signs in enumerate(SIGNS):
                b0 = report(j, signs[0])
                m, q = settings(b0)
                b1 = report(j+q+e1, signs[1])
                b2 = report(j+m+e1+e2, signs[2])
                x0, x1, x2 = [-2*log(t/F) for t in (b0, b1, b2)]
                assert min(x0, x1-x0, x2-x1) > Q(1, 10**10)
                value = m*(x1-x0)/(x2-x0)-q
                code = 2*e1-e2
                assert abs(value-Q(code, 3))+EPS < Q(".0013")
                row = [n, e1, e2, case, m, cell(b0, 30), cell(b1, 30), cell(b2, 30)]
                for c, mod in ((Q(18, 5), 6), (Q(4), 4)):
                    label = encode(x0, x1, q, c, mod)
                    z, guess = decode(x0, x2, m, q, c, mod, label)
                    if z != (code if mod == 6 else -e1-e2) or guess != n:
                        misses.append((n, e1, e2, case, mod))
                    row.extend((label, z, guess))
                yield row


def controls():
    for p in (178, 180, 1000, 10000):
        m = 639*p//2
        z = 400*P/(m+Q(".5"))**2
        b = F*(1-z)
        d = P*R/p
        u = -2*log(b/F)
        assert settings(b) == (m, m//3)
        for s in (-1, 0, 1):
            n = p*(m+s)
            k = n/R
            assert n % 2 == 0 and n >= 10**7
            assert k*d == (m+s)*P and k*d > 120000+EPS
            phase = k*u-P
            assert Q(".0045")+EPS < phase < Q(".0051")-EPS
            assert k*u < Q("4.72") and u+d+EPS < Q(".045")
            patterns = sum(a+bias == s for a, bias in PAIRS)
            assert patterns == 1+abs(s)
            yield p, s, n, m, cell(b, 30), cell(b*exp(-d/2), 30), cell(phase, 12), patterns


def write(name, columns, rows):
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("524 wrote", len(rows), "rows in", name)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constant_checks()
    misses = []
    data, ctrl = list(tests(misses)), list(controls())
    write("tests.csv", "n e1 e2 case m b0 b1 b2 r6 z6 n6 r4 z4 n4", data)
    write("controls.csv", "p s n m b0 b2 phase patterns", ctrl)
    print("524 missed forecasts", misses)
