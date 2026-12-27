"""530. Verify range calibration and construct noisy two-height readings."""
import csv
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
R, LAMBDA = Q(5, 2), Q("1.2772585")
LIMIT, TRIGGER = 15811300000, Q(".999999")
S = 10**124
PAD = Q(1, 10**65)


def atan(d):
    assert 221*d**221 > S
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(110))


PI = (16*atan(5)-4*atan(239)).limit_denominator(S)
T = PI*R/2


def root(x):
    return Q(isqrt(x*S*S//1), S)


def exp(x):
    assert abs(x) <= 2
    p, z = S, x*S//1
    for i in range(160, 0, -1):
        p = S+z*p//(S*i)
    return Q(p, S)


F = exp(-T/2)


def log_time(b):
    v = 1-b/F
    assert 0 < v < Q(".025")
    p, z = 0, v*S//1
    for i in range(85, 0, -1):
        p = S//i+p*z//S
    return Q(2*p*z//S, S)


def down(x, digits):
    a, b = [((x+sign*PAD)*10**digits)//1 for sign in (-1, 1)]
    assert a == b
    return a


def estimates():
    assert S*2**161*8 < factorial(161)
    assert 40**85 > S
    k = Q(4*10**6)
    t, r = root(k), root(R**3)
    eps = 1/root((k*R)**3)
    dark = Q("1.002")/k**2
    assert 1+7481/k < Q("1.002") and dark < Q(".003")*eps-PAD
    assert 2*LIMIT*eps+PAD < TRIGGER
    assert 1-PI/(2*(k-Q(".25")))-dark-2*eps-PAD > TRIGGER
    assert 1-2*eps-dark > Q(".999999")
    assert 1+10/k+6*k*eps+PAD < 2
    assert exp(Q(-2))-PAD > Q(".135")
    assert 1/(1-Q("2.003")*eps/Q(".135"))+PAD < Q("1.000001")
    assert 2*Q("1.000001")*(1+1/Q(".135"))*Q("2.003")/r+Q("4.01")/t+PAD < 10
    assert PI/2-T/4-PAD > Q(".58")*(1+Q(".25")/k)
    assert 10/t < Q(".58")
    assert (2*PI+T/4)/(k-Q(".25"))+2/k+T+PAD < 4
    assert PI/(1+Q(".25")/k)-20/t-PAD > Q("3.131")
    assert 2*PI/(1-Q(".25")/k)+20/t+PAD < Q("6.294")
    assert Q("6.294")+10/t < Q("6.3")
    assert Q("3.131")/2-Q("6.294")**2/(8*k) > Q("1.565")
    assert 20*root(PI/Q("3.147"))-1/t-PAD > Q("19.8")
    assert 20*root(PI/Q("1.565"))+PAD < Q("28.4")
    assert Q("28.4")*PI/(1-Q(".25")/k)+PAD < 90
    assert T+Q("8.3")/k+90/t+PAD < 4
    assert (exp(45/t)-1)*exp(Q(2))+4/(Q(".135")*k**2)+PAD < Q(".2")
    diff = 2*Q("1.000001")*(2/Q(".135")+Q("1.003")*Q(".2"))/r+Q("8.1")/t
    assert diff+PAD < Q("7.7")
    assert PI/(1+Q(".25")/k)-Q("7.7")/(k*Q("19.8"))-PAD > Q("3.14")
    spacing = Q("7.7")*(1+Q(".25")/k)/(Q("19.8")*Q("3.14"))
    assert spacing+(Q("6.3")/k+45/t)/4+PAD < Q(".132")
    assert 10/t+(Q(".4")*Q("6.294")+Q("6.3")/4)/k < Q(".006")
    area = (T-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
    assert area+Q(".006")+LAMBDA*Q(".132")+PAD < PI/4+LAMBDA/5
    # The potential increase when I rises to 1+2/k² exceeds launch kinetic energy.
    x = 1+2/k**2
    assert (k*k-1)*(x-1)/2+(x*x-1)/4 > Q(25, 32)


def read(b, bp, wait):
    x, xp = log_time(b), log_time(bp)
    assert xp-x > Q(1, 10**5)
    r = PI*wait/(xp-x)
    start = (R*r)//1
    kept = []
    for n in (start, start+1):
        if n < 10**7:
            continue
        drift = abs(r-n/R)
        angle = (r*x+PI*n/2) % PI
        error = min(angle, PI-angle)
        joint = error+LAMBDA*drift-PI/4-LAMBDA/5
        assert abs(drift-Q(".4")) > PAD and abs(joint) > PAD
        if drift < Q(".4") and joint < 0:
            kept.append(n)
    return kept[0] if len(kept) == 1 else 0


def row(n, gain, e, d, p, q):
    k = n/R
    eps = 1/root(n**3)
    offset = 10**30 if gain == 1 else -10**30
    launch = offset+gain*(1+e*eps)
    dark = offset+gain*d*eps
    def normalized(y):
        return (offset+gain*y-dark)/(launch-dark)
    j = n//2+2
    def envelope(i):
        return exp(-i*PI/(2*k))
    assert 2/k**2+PAD < eps/100
    assert normalized(envelope(j-2)-2/k**2-eps)-PAD > F
    assert normalized(envelope(j-1)+2/k**2+eps)+PAD < F
    b = normalized(envelope(j)+Q(".99")*p*eps)
    assert 1-b/F > Q(1, 10**13)
    count = 20*root(PI/(1-b/F))
    m = count//1
    assert m+PAD < count < m+1-PAD
    bp = normalized(envelope(j+m)+Q(".99")*q*eps)
    return n, gain, e, d, p, q, m, down(b, 35), down(bp, 35), read(b, bp, m)


def control(ratio):
    n = 10**7
    a = TRIGGER-2*ratio/root(n**3)
    b = 2*ratio/root((n+1)**3)-1-2/(n/R)**2
    assert min(abs(a), abs(b)) > PAD
    return ratio, down(a, 12), down(b, 12), int(a > 0), int(b > 0)


def write(name, columns, rows):
    with (HERE/name).open("w", newline="") as target:
        w = csv.writer(target, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    estimates()
    tests = [row(10**power+1, gain, *signs) for power in (7, 10, 13)
             for gain in (1, LIMIT) for signs in product((-1, 1), repeat=4)]
    controls = [control(x) for x in (1, 10**9, LIMIT, 15811400000, 10**12)]
    write("tests.csv", "n G e d p q m b bprime recovered", tests)
    write("controls.csv", "Q trigger copy recovery ambiguity", controls)
    missed = [r[:6] for r in tests if r[0] != r[-1]]
    missed += [r for i, r in enumerate(controls) if r[-2:] != (int(i < 3), int(i >= 3))]
    print("530", len(tests), "measurements", len(controls), "controls")
    print("530 missed forecasts", missed)
