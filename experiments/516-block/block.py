"""516. Integer series, fixed-point centers and analytic peak bounds."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 10**160
PAD = Q(1, 10**62)
R = Q("2.5")


def arc(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(130))


def exp(x):
    assert abs(x) < 2
    y, v = (x*S)//1, S
    for j in range(180, 0, -1):
        v = S+y*v//(S*j)
    return Q(v, S)


def root(n):
    return Q(isqrt(n*S*S), S)


PI = Q(((16*arc(5)-4*arc(239))*S)//1, S)
T = R*PI/2
F = exp(-T/2)
C = 3*PI/80
STAR = F*R**2*C


def kap(t, envelope):
    return Q(9, 4)-17*t/64-11*envelope/16


def guards():
    assert 20*S < 5**261 and 2**181*S < factorial(181)
    assert 1 < kap(T, F)-PAD < kap(T, F)+PAD < Q("1.875")
    k, x, c = 4*10**7, Q(".001"), Q(".118")
    assert Q(".117") < C-PAD < C+PAD < c
    assert T+6*x+Q("1.6")/k+PAD < 4
    assert (3*PI/2+T/4+PAD)/(1-Q(".25")/k) < Q("5.71")
    assert PI/(1-Q(".25")/k)+PAD < Q("3.15")
    assert (PI/2-T/4-PAD)/(1+Q(".25")/k) > Q(".58")
    assert Q("1.875")+Q(7486, k) < 2
    assert Q(2, k)+x*(c+4*x+Q(7600, k)) < Q(".001")
    # min(report, true height) >= F(1-3x-3x/k)
    assert (3+Q(3, k))*(1+4*x) < 4
    assert Q(".43")*Q("3.15")/2 < 1
    # Y <= C-2x. The frequency and phase errors use different peaks.
    assert 4-4*c-1 > 2
    assert PI/8+2*c+PAD < 1 and 2-4/(PI-PAD)-8/((PI-PAD)*k) > 0
    assert 4*(2-2*c)/(PI+PAD) > Q("1.5")
    assert (Q(".15")*Q("5.71")/k+Q("5.71")**2/(8*k*k)
            +2*(1+Q(".4")/k)*(Q(2, k)+(1+4*x)*x*c) < Q(".0004"))
    assert Q(".30")*Q("1.18")-Q(".5488")/4-Q(".29")*Q(".069")-PI/16-PAD > Q(".0004")
    # Derivative lengths for the perturbed harmonics.
    h = Q(".001")
    p, b, r, d = Q(".25"), Q(".2"), Q(".16"), Q(".128")
    assert Q(".075")*PI*x+PAD < h
    assert p**4+b*b < p*p and (3*p*b)**2+(r+p**3)**2 < p*p
    assert Q(4, 27) < Q(".4")**2
    extra = (p+Q(".4")*h)**2*(b+Q(".16")*h)-p*p*b
    real = max(p**4+4*p*r, 3*b*b+Q(".192")*h)
    imag = d+6*(p*p*b*Q(".4")+extra)
    assert real**2+imag**2 < p*p
    # Center displacement, log discrepancy and raw error.
    assert PI+Q(".075")*PI/k+PAD < Q("3.15")*(1-p/k)
    assert (Q("3.15")**2/8+Q(".06")*PI+Q(".075")*PI**2+PAD) < Q("2.2")
    assert Q(".43")*Q("3.15")+Q("1.1") < Q("2.5")
    assert Q("1.875")*Q("1.6") == 3
    assert (Q("1.575")+Q(2, k))*(1+2*x) < 2
    assert (1+Q(".8")/k)**2 < 1+Q(2, k)
    assert 4+4*x < 5
    assert Q("2.5")+5*(c+Q("2.5")*x+Q(7490, k)) < 4
    # g at gamma=1/2. Bound w/sqrt(n) and x for even n>=10^10.
    assert Q(".4")*PI+Q("1.875")+PI**2/2+PAD < 9
    w = Q("12.65")
    assert (w-Q(2, 10**5))**2*R*(PI-Q(9, 4*10**9)) > 400*PI+PAD
    assert w*R/10**5 < x
    assert F*R**2*w*(C+4*w*R/10**5+Q(7600, 4*10**9))+PAD < Q("1.33")


def fib(i):
    a, b = 0, 1
    for _ in range(i):
        a, b = b, a+b
    return a


def trig(t):
    # Use sin(.8 t)=2 sin(.4 t) cos(.4 t).
    assert abs(t) < Q(".01")
    z = (t*S/R)//1
    a = b = S
    for j in range(180, 0, -2):
        a = S-z*z*a//(S*S*j*(j-1))
        b = S-z*z*b//(S*S*(j+1)*j)
    return Q(2*a*z*b, S**3), Q(a, S)


def height(n, s, delta, distance):
    speed = (n+2*s)/R
    y = distance/speed
    for _ in range(20):
        a, b = trig(y)
        turn = (-1)**s*(delta*b-(1-4*delta)*5*a/16)
        old, y = y, (distance+turn)/speed
    assert abs(y-old) < Q(1, 10**120)
    t = T-y
    envelope = exp(-t/2)
    center = envelope*(1+kap(t, envelope)/speed**2)
    width = envelope*7486/speed**3
    return center-width, center+width


def allowance(n, w):
    k = n/R
    assert 1 <= w <= k/1000 and 10**8 <= n < 10**16
    gap = F*R**2*(4*w/k+7600/(w*k))
    return STAR-gap, STAR+gap


def report(n, distance):
    k = n/R
    return F*exp(distance/(2*(k+Q(".4")))+kap(T, F)/k**2)


def check(n, w, delta, distance):
    measured = report(n, distance)
    assert (measured-F if distance >= 0 else F-measured) > PAD
    _, bound = allowance(n, w)
    for s in (0, 1):
        for end in height(n, s, delta, distance):
            assert abs(end-measured)*(n+2*s)**2/w+PAD < bound
    return cell(measured, 40)


def cell(t, places=12):
    i = ((t-PAD)*10**places)//1
    assert i == ((t+PAD)*10**places)//1, "open rounding"
    return i


def blocks(misses):
    for idx in (40, 50, 61, 70):
        n = fib(idx)
        assert n % 2 and fib(idx+1) > n+2
        for j, m in enumerate((1, isqrt(n), n//5000)):
            w = 2*m-1
            lo, hi = allowance(n, w)
            if not (Q(".099") < lo-PAD < STAR < hi+PAD < Q(".108")):
                misses.append(("interval", idx, m))
            if j == 1 and idx == 70 and hi-lo+PAD >= Q(".00001"):
                misses.append("last square root")
            first = check(n, w, 0, PI*w/2)
            last = check(n, w, 0, -PI*w/2)
            yield n, m, w, first, last, cell(lo), -cell(-hi)


def adaptive(misses):
    limit = 40000*STAR/root(10**7)
    for idx in (51, 60, 69, 78):
        n = fib(idx)
        assert n % 2 == 0 and fib(idx+1) > n+2
        b = report(n, -2*PI)
        square = 400*PI/(1-b/F)
        g = isqrt(square//1)
        assert g*g+PAD < square < (g+1)**2-PAD
        w = g+2
        _, cost = allowance(n, w)
        upper = cost*w/root(n)
        delta = Q(".075")*PI*w*R/n
        check(n, w, delta, 0)
        check(n, w, delta, -PI)
        second = check(n, w, delta, -2*PI)
        last = check(n, w, delta, -w*PI)
        l1, _ = height(n, 1, 0, -w*PI)
        _, u0 = height(n, 0, 0, -w*PI)
        plain = (l1-u0)/(1/(n*root(n))+1/((n+2)*root(n+2)))
        if not (Q("1.307") < limit-PAD < limit+PAD < upper-PAD < Q("1.33")-2*PAD):
            misses.append(("adaptive", idx))
        if plain-PAD <= Q("2.5"):
            misses.append(("plain", idx))
        if idx == 78 and upper-limit+PAD >= Q(".0001"):
            misses.append("last stride")
        yield n, g, second, last, cell(limit), -cell(-upper), cell(plain)


def write(name, fields, rows):
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print("516 wrote", name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guards()
    misses = []
    tests, controls = list(blocks(misses)), list(adaptive(misses))
    write("tests.csv", "n m w first last lower upper", tests)
    write("controls.csv", "n g second last limit upper plain", controls)
    print("516 missed forecasts", misses)
