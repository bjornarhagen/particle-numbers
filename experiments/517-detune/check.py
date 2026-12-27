"""517. Fourier construction and independent marker and report checks."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 1 << 340
ERR = Q(1, 10**55)


def atan(d):
    return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(200))


PI = Q((4*GRID*(atan(2)+atan(3)))//1, GRID)


def sine(x):
    # Called on arguments of size below seven. Absolute rounding
    # propagation is bounded by 180 exp(7) units.
    assert abs(x) < 7 and factorial(181) > 7**181*GRID
    term = GRID
    s = 0
    for i in range(1, 181):
        term = (term*x)//i
        if i % 2:
            s += (-1)**(i//2)*term
    return Q(s, GRID)


def decay(t):
    assert 0 < t/2 < 2 and factorial(121) > GRID*2**122
    total = term = GRID
    for j in range(1, 121):
        term = (term*t)//(2*j)
        total += term
    return Q(GRID, total)


def unit(x, d=12):
    a = ((x-ERR)*10**d)//1
    assert a == ((x+ERR)*10**d)//1
    return a


def profile(m):
    u = sine(PI/m)
    beta = PI*(m-2)/(2*m)
    trig = [sine(j*beta)/j for j in range(1, 5)]
    c = -10*PI/m

    def modes(b):
        # Solve for the vanishing constant mode first.
        a = (Q(1, 2)+2*b*u-c*(Q(3, 4)+u*u))/(1+2*u*u)
        h = [2*a*u-b*u*u-3*b/4+3*c*u/2, b*u-(a+c*u*u+c)/2,
             -b/4+c*u/2, -c/8]
        return a, h, sum(x*y for x, y in zip(h, trig))

    start = modes(Q(0))[2]
    change = modes(Q(1))[2]-start
    assert change < -Q(".6")
    b = (-2*PI/(5*m)-start)/change
    a, h, integral = modes(b)
    assert integral == -2*PI/(5*m)
    # Positive Q and positive factor of (x-u) in the derivative.
    assert a > Q(".50") and abs(b) < Q(".011") and abs(c) < Q(".062")
    assert 0 < u < Q(".007")
    assert 2*Q(".427") > Q("1.007")*Q(".135")
    for x in (-1, 1):
        assert (x-u)**2*(a+x*b+c)+ERR < Q(1, 2)
    assert abs(h[1])+ERR < Q(1, 4)
    for j, upper in enumerate((16, 21, 31, 46)):
        residual = sum(abs(h[i-1])*Q(2*i, 5)**j for i in (1, 3, 4))
        assert residual+ERR < Q(upper, 1000)
    assert sum(abs(h[i-1])*Q(abs(16-4*i*i), 25) for i in (1, 3, 4))+ERR < Q(".025")
    return a, b, c


def derivatives():
    # |cos(2 theta)| bins and independent residuals for orders 0 to 3.
    for i in range(50):
        w = Q(1+isqrt(10**8*(2500-i*i)), 50*10**4)
        z = Q(i+1, 50)
        p = min(Q(".25"), Q(".25")*z+Q(".016"))
        v = Q(".20")*w+Q(".021")
        y = Q(".16")*z+Q(".031")
        r = Q(".128")*w+Q(".046")
        assert p**4+v*v < Q(1, 16)
        assert 9*p*p*v*v+(y+p**3)**2 < Q(1, 16)
        real = max(p**4+4*p*y, 3*v*v+p/10)
        assert real**2+(r+6*p*p*v)**2 < Q(1, 16)


def examples(m, t, F):
    n = 10**7+((m-1-10**7) % m)
    assert (n+1) % m == 0 and m % 2 == 0
    a, b, c = profile(m)
    k = Q(2*n, 5)
    cost = F*(15*PI/64+Q(7700*125, 8*n))
    kappa = Q(9, 4)-17*t/64-11*F/16
    pair = []
    for i in range(2):
        x = (Q(1, 2)-i)*PI
        y = 1+(x*(k/2-Q(1, 5))+x*x/8+kappa)/(k*k)
        for s in (0, 1):
            count = n+2*s
            j = ((n+1)//m)*(m//2-1)-1+s+i
            assert Q(count*(m-2)+4*s-2, 2*m)-j == Q(1, 2)-i
            center = 1+(x*(k-Q(5+6*s, 20))/2+x*x/8+kappa)/(k*k)
            assert F*count**2*(abs(center-y)+7600/k**3)+ERR < cost
        assert (1-2*i)*(y-1) > ERR
        pair.append(unit(y*F, 35))
    return (m, n, *map(unit, (a, b, c)), *pair, -unit(-cost))


def rows():
    T = 5*PI/4
    quarter = decay(T)*15*PI/64
    for m in (8192, 4096, 2048, 1024, 512):
        t = T*(m-2)/m
        assert Q("3.895") < t < T < 2*T-t < Q("3.948")
        F = decay(t)
        lim = 15*PI*F/64
        gap = F*Q(7700*125, 8*10**7)
        assert Q(".1") < lim-gap < quarter < lim-gap/100
        assert lim-gap > quarter-decay(T)*Q(7700*125, 8*10**7)
        # Direct margin is smaller since both increase at slope .45.
        base = 9*t/20-T/2
        short = base+Q(196788, 10**6)
        other = base+Q(20483985, 10**8)
        assert (short > 0) == (m == 8192) and other > 0
        test = (m, unit(short), unit(other), unit(lim-gap),
                unit(lim-gap/100), unit(lim), -unit(-lim))
        yield test, examples(m, t, F)


def control():
    root = Q(isqrt(2*GRID*GRID), GRID)
    p = Q(".223")
    assert PI*root*(1+Q(1, 10**18))/20+ERR < p
    assert p*p+p*2/5 < Q(".25")
    assert 3*p*p*2/5+p*4/25+p**3 < Q(".25")
    assert p**4+7*p*p*4/25+p*8/125+6*p**3*2/5 < Q(".25")
    d = PI/20
    W = Q(6250001, 10**6)*decay(5*PI/8)*(PI*(Q(".2")-d)/4+Q(1, 10**7))
    assert W+ERR < Q(".10")
    return -unit(-W)


def compare(path, header, expected, details):
    with (ROOT/path).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        records = [tuple(map(int, row)) for row in reader]
    assert len(records) == len(expected) == 5
    for row, calc in zip(records, expected):
        assert row == calc, (row, calc)
        if details:
            print(path, *row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    derivatives()
    tests, controls = zip(*rows())
    compare("tests.csv", "M short long floor7 floor9 limit_lo limit_hi", tests, args.details)
    compare("controls.csv", "M n a b c h l cost", controls, args.details)
    print("517 verified five thresholds and examples",
          "M=4 upper coefficient in trillionths", control())
