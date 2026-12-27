"""520. Check a two-harmonic interpolation box for the intended return indices."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
S = 10**130
EPS = Q(1, 10**68)
R = Q("2.5")


def arc(d):
    return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(104))


PI = Q(((16*arc(5)-4*arc(239))*S)//1, S)
T = 5*PI/4


def exp(t):
    assert abs(t) < 2
    z = (S*t)//1
    y = S
    for i in range(160, 0, -1):
        y = S+z*y//(S*i)
    return Q(y, S)


def basis(y):
    assert 0 < y < Q(".045")
    x = (S*y/R)//1
    a = b = S
    for i in range(100, 0, -2):
        a = S-x*x*a//(S*S*i*(i-1))
        b = S-x*x*b//(S*S*i*(i+1))
    return Q(a, S), Q(5*a*x*b, 2*S**3)


def bounds():
    k = 4*10**6
    assert 20*S < 5**209 and 2**161*S < factorial(161) and S < 10**100*factorial(100)
    assert PI+EPS < Q("3.1416") and PI-EPS > Q("3.14159")
    p, a = Q("3.1416"), Q("4.72")
    assert Q("1.568") < (PI+Q(".005"))/2-a*a/(8*k)-EPS
    assert 3*PI/2+EPS < a < Q("3.145")*2
    assert 400*(PI-EPS)/Q("3.145") > Q("19.81")**2
    assert 400*p/Q("1.568") < Q("28.32")**2
    assert Q("19.81")-Q(2, 2000) > Q("19.8")
    assert Q(1, 39600)+Q(1, 10**7) < Q(".000026")
    assert (PI-EPS)*39600/Q("1.000026") > 120000
    assert a/k+(Q("28.32")/2000+Q(2, k))*p < Q(".045")
    assert T+Q(".045")+Q(2, k)+EPS < 4
    # Slopes and interpolation. Eliminate alpha first.
    A, B, V = Q(".006"), Q(".201"), Q(".0052")
    assert Q(".005")+a*Q(".000026")+Q(8, k) < V
    assert 1-(a/R/k)**2/2 > Q(".999999")
    assert 1-Q(".036")**2/2 > Q(".9993")
    assert Q(".999999")*Q(".9993") > Q(".999")
    assert Q(".2")+Q(16, 120000)+Q(".0072")*V < B*Q(".999")
    assert V+a*B/k < A*Q(".999999")
    # Physical derivatives of the angle and the unit phase.
    v, r, t, z = [A/R**j+B*(2/R)**(j-1) for j in range(1, 5)]
    assert max(v, v*v+r, 3*v*r+t+v**3) < Q(".25")
    assert (v**4+4*v*t+3*r*r)**2+(z+6*v*v*r)**2 < Q(1, 16)
    # True height and sign checks.
    assert Q(8, 4)/(k-Q(".25"))+4 < 5
    assert (8+a/4)/k < Q(".001")
    assert Q(".004")/(1+Q(".25")/k) > Q(4, k)
    assert Q("1.875")+Q(7486, k) < 2
    assert Q(".56")-Q(7486, k) > Q(".55")
    # Adjacent branches and support of the zero-ripple case.
    assert Q("28.32")+Q(1, 2000) < Q("40.5")
    assert (10**7-Q(".955"))/(Q("28.32")*2000+1) > Q("176.5")
    assert Q("176.5")-2*Q(".955") > 174
    assert 2*(T/4-2*Q(".418")**2+Q(".002"))+EPS < Q("1.3")
    assert Q("70.764")*Q("6.288")/k < Q(".00012") < PI/2-Q("1.3")-EPS
    assert 2*Q(".955")/10**7+(1+Q(".955")/10**7)*Q(2, 39600) < Q(".0001")
    assert Q("1.0001")/Q(".9999") < Q("1.001")
    assert Q("1.001")*(3*PI/2+Q(4, k))+EPS < 2*PI-Q(4, k)
    assert Q(".55")/((1+Q(".8")/k)**2+Q(".55")/k**2) > Q(".54")
    assert Q(".6")*PI/(1+Q(".8")/k)+Q(".54")-EPS > 2


def boxes(k, speed, j, g, a, u, d):
    assert j > 1 and j+g < speed*R
    c, z = basis(u)
    f, y = basis(u+d)
    det = c*y-f*z
    assert det > Q(".999")*d+EPS
    p = a-speed*u
    slope = g*PI/d-speed
    assert abs(slope) < Q(".2")
    assert abs(p)+8/k < Q(".0052")
    for v in (-8/k, 8/k):
        for w in (-8/k, 8/k):
            b0, b1 = p+v, p+d*slope+w
            alpha = (b0*y-b1*z)/det
            beta = (c*b1-f*b0)/det
            assert abs(alpha)+EPS < Q(".006") and abs(beta)+EPS < Q(".201")
            edge = a-PI-alpha
            assert edge > Q(".004")+EPS and edge-PI < -EPS
            assert abs(c*alpha+z*beta-b0) == abs(f*alpha+y*beta-b1) == 0
    assert Q(".25")*(8/k)/(speed-Q(".25"))+4/speed < 5/k
    return slope


def read(g, u, d):
    speed = g*PI/d
    vals = []
    j = (R*speed)//1
    for i in range(max(10**7, j-1), j+3):
        f = abs(speed-i/R)
        if f > Q(".382"):
            continue
        b = T/4-2*(Q(".25")+max(0, f-Q(".132")))**2+Q(".002")
        dist = min(abs(speed*u+PI*((i % 2)-2*z)/2) for z in range(4))
        assert abs(dist-b) > EPS
        if dist < b:
            vals.append(i)
    return vals[0] if len(vals) == 1 else 0


def cell(x, places=12):
    a = ((x-EPS)*10**places)//1
    assert a == ((x+EPS)*10**places)//1, "open rounding"
    return a


def fib(i):
    a, b = 0, 1
    for _ in range(i):
        a, b = b, a+b
    return a


def sample(n, h, idx, misses):
    k = n/R
    j = n//2+1+n % 2
    a = PI*(2*j-n)/2
    u = (a+(0 if n % 2 else Q(".005")))/k
    b = exp(-(T+u)/2)
    square = 400*PI/(1-b/exp(-T/2))
    m = isqrt(square//1)
    assert m*m+EPS < square < (m+1)**2-EPS
    g = m+h
    q = 2*((n+g)//(2*g))
    assert -g < g*q-n <= g
    speed = (n+q)/R
    d = (2*g+1)*PI/(speed+k)
    assert k*d > 120000 and u+d < Q(".045")
    pre = boxes(k, k, j, g, a, u, d)
    post = boxes(k, speed, j+q//2, g+1, a, u, d)
    assert pre == -post == (g*q-n)/(R*(2*g+1))
    first, last = read(g, u, d), read(g+1, u, d)
    bare = a if n % 2 else 2*PI
    upper = exp(-(T+bare/k)/2)*(1+2/k**2)
    lower = exp(-(T+bare/speed)/2)*(1+Q(".55")/speed**2)
    gap = Q(n*isqrt(n*S*S), S)*(lower-upper)
    if n == 10**7 and q != 176:
        misses.append(("offset", n, h))
    if idx and not n < n+q < fib(idx+1):
        misses.append(("Fibonacci", n, h))
    if (first, last) != (n, n+q):
        misses.append(("reader", n, h))
    if not Q(".05")+EPS < gap < Q(".065")-EPS:
        misses.append(("bare", n, h))
    test = n, h, m, q, cell(b, 40), cell(exp(-(T+u+d)/2), 40), (pre*10**12)//1
    control = n, h, g, first, last, cell(gap)
    return test, control


def write(name, fields, rows):
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print("520 wrote", len(rows), "rows in", name)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bounds()
    misses = []
    cases = [(10**7, 0), (10**7+1, 0)]+[(fib(i), i) for i in (36, 37, 51, 60)]
    tests, controls = zip(*(sample(n, h, i, misses) for n, i in cases for h in (-1, 0)))
    write("tests.csv", "n h m q b bprime D", tests)
    write("controls.csv", "n h g short long bare", controls)
    print("520 missed forecasts", misses)
