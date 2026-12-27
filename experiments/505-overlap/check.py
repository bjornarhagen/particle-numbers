"""505. Independent replay using polynomials in the cosine of the angle."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


PROFILE = (
    728170588934, -12311307369, -112572913858, 22027250131, -3914325926, -21127180588, 11817126258, 10627033146,
    2409247658, 1134264265, -1745642953, 86923203, 688444579, -307418149, -100753034, -34397561,
    193924770, -92642231, 55938316, -49764415, -57702733, 6706705, -50124610, 71299886,
    63344265, -21547182, -22444270, -11386282, 2459490, 4966008, -13435766, -4862549,
    5881034, 10470978, -3973943, -1432861, 162277, -5044083, 2151227, 1065897,
    2785228, 3243112, -4056659, -1856364, -375645, -504895, -676783, -2217975,
    135689, -576222, 784102, -1330845, -888171, -314270, -400316, 475170,
)
Z = 1 << 360
ERR = F(1, 10**52)


def arctan(d):
    out = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(200))
    assert Z < 401*d**401
    return out


def alpha():
    # Solve x²+x=1 for 1-alpha.
    lo, hi = 0, Z
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*(mid+Z) < Z*Z:
            lo = mid
        else:
            hi = mid
    return F(Z-lo, Z)


PI = F((4*(arctan(2)+arctan(3))*Z)//1, Z)
BETA = PI*alpha()
END = PI*63/400


def cos(x):
    assert 0 <= x <= PI
    h = (x*Z)//2
    # Cosine of the half angle by summing alternating terms.
    y = term = Z
    for m in range(2, 162, 2):
        term = term*h*h//(Z*Z*m*(m-1))
        y += term if m % 4 == 0 else -term
    return 2*y*y//Z-Z


def poly(a, x):
    out = 0
    for v in reversed(a):
        out = v*Z+out*x//Z
    return out


def derivative(p):
    return [j*v for j, v in enumerate(p) if j]


def basis():
    seq = [[1], [0, 1]]
    for _ in range(2, len(PROFILE)+1):
        a = [0]+[2*t for t in seq[-1]]
        for j, v in enumerate(seq[-2]):
            a[j] -= v
        seq.append(a)
    return seq[1:]


CHEB = basis()


def combine(values):
    p = [0]*(len(values)+1)
    for a, t in zip(values, CHEB):
        for j, v in enumerate(t):
            p[j] += a*v
    return p


def rounded(t, digits=9):
    assert ((t+ERR)*10**digits)//1 == ((t-ERR)*10**digits)//1, "open rounding"
    return (t*10**digits)//1


def angle_polynomials(coeffs):
    c, s = cos(BETA), cos(PI/2-BETA)
    u, v = [], []
    for j, (a, t) in enumerate(zip(coeffs, CHEB), 1):
        # T'_j(cos x) sin x = j sin(jx).
        u.append(a*poly(derivative(t), c)*s//(Z*j*j))
        v.append(a*poly(t, c)*2//5)
    return combine(u), combine(v)


def data(polys, angle):
    x = cos(angle)
    u, v = [F(poly(p, x), Z*Z*10**12) for p in polys]
    assert u-ERR > F(3, 10)
    d = BETA*v/(2*u)
    return (rounded(u), rounded(v), rounded(d)), d


def angles(polys):
    n = 800
    for j in range(n+1):
        x = cos(j*END/n)
        u, v = [F(poly(p, x), Z*Z*10**12) for p in polys]
        assert u-ERR > F(599990, 10**6) and v+ERR < F(14, 100)
        assert BETA*v/2-F(109, 1000)*u-ERR > F(4, 10**6)
    bound = [sum(abs(a)*j**p for j, a in enumerate(PROFILE, 1))
             for p in (1, 2)]
    assert max(bound[0], 2*bound[1]//5+1) < 6*10**12
    assert 6*F(1, 2)**2/(8*n*n) < F(1, 10**6)
    assert END+ERR < F(1, 2)
    assert (BETA/2+F(1, 10**11))/F(599989, 10**6)+ERR < F(100001, 100000)
    assert BETA*F(140001, 2*599989)+ERR < F(1, 4)


def derivatives():
    # a,b,c,d are physical derivatives. Bound each and its first two
    # angular derivatives, then bound component curvatures by product rules.
    bounds = ((400, 700, 2500), (260, 1000, 7000),
              (350, 2500, 34000), (1000, 14000, 311000))
    for order, limits in enumerate(bounds):
        for offset, high in enumerate(limits):
            total = sum(abs(a)*j**(order+offset) for j, a in enumerate(PROFILE, 1))
            assert total*F(100001, 100000)*F(2, 5)**(order+1) < high*10**9
    # Twice differentiated products, adding component bounds.
    a, b, c, d = [[F(x, 1000) for x in row] for row in bounds]
    aa = (a[0]**2, 2*a[0]*a[1], 2*(a[1]**2+a[0]*a[2]))
    def curvature(x, y):
        return x[0]*y[2]+2*x[1]*y[1]+x[2]*y[0]
    upper = (a[2], aa[2]+b[2], 3*curvature(a, b)+c[2]+curvature(aa, a),
             curvature(aa, aa)+4*curvature(a, c)+3*curvature(b, b)
             +d[2]+6*curvature(aa, b))
    n = 8000
    assert max(upper)*F(22, 7)**2/(8*n*n) < F(1, 10**5)
    factor = 100001
    denom = 100000*10**12
    p = combine(PROFILE)
    g = derivative(p)
    h = derivative(g)
    r = derivative(h)
    for j in range(n+1):
        x = cos(PI*j/n)
        ss = Z-x*x//Z
        v, w, t, u = (poly(poly0, x) for poly0 in (p, g, h, r))
        # Remove one sin(angle) from each odd angular derivative.
        a = v*factor*2//(5*denom)
        b = -w*factor*4//(25*denom)
        c = (ss*t-x*w)*factor*8//(125*Z*denom)
        d = (Z*w+3*x*t-ss*u)*factor*16//(625*Z*denom)
        a2, b2 = a*a//Z, ss*b*b//(Z*Z)
        f3, f4 = c-a2*a//Z, d-6*a2*b//Z
        g4 = (a2*a2-4*a*c)//Z-3*b2
        norms = a2, a2*a2//Z+b2, (9*a2*b2+f3*f3)//Z, (g4*g4+ss*f4*f4//Z)//Z
        assert max(norms)*10**12 < Z*249979**2
    # Lower scales lose at most t(1-t²) times the extra terms.
    assert 1+36*16 < 32**2


def common():
    t = 5*BETA/2
    v = (t*Z)//2
    s = term = Z
    for i in range(1, 161):
        term = term*v//(i*Z)
        s += term
    marker = F(Z, s)
    assert marker+ERR < F(22314, 10**5)
    kap = F(25, 16)+11*(1-marker)/16-17*t/64
    a, b = 0, 1
    for digit in bin(60)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if digit == "1":
            a, b = b, a+b
    k = F(2*a, 5)
    drift = PI*(1-alpha())**60
    assert k > 4*10**11 and drift+ERR < F(1, 10**11)
    heights = []
    for index in range(2):
        x = drift+BETA/2-index*PI
        shift = x*k/2+kap+x*(5*x-4)/40
        assert (-1)**index*shift > ERR
        heights.append(rounded(marker*(1+shift/(k*k)), 42))
    return heights


def constants():
    assert 2**161*Z*8 < factorial(161)
    # Binary unit 1/Z. Arctangent tails cost <8 units. Rotation and
    # exponential sums cost <10^8 units by the factorial series for
    # exp(2), including input error. T_j has coefficient sum at most
    # (1+sqrt(2))^j by its recurrence. Three differentiations and the
    # corresponding Horner evaluations on |x|<=1+10^-95 each allow a
    # total bound <10^32 on propagation of argument and trim errors.
    # In angle_polynomials the second evaluation is a weighted sum of
    # T_j(cos theta) of magnitude <=1, so errors in the individual
    # harmonic weights add with at most 56-fold amplification.
    assert 3**56*56**4 < 10**35
    assert 56**4*F(5, 2)**56 < 10**32
    assert F(10**53, Z) < ERR
    assert (PI-BETA)*182/4000+ERR < F(9, 100)
    assert BETA*151/1000-ERR > F(18, 100)
    assert 14+(1+F(161, 100*4*10**11))*81005 < 4*10**5
    assert (F(5, 2)+F(1, 4*10**11))**2 < F(6250001, 10**6)
    assert F(22314, 10**5)*F(6250001, 10**6)*(
        F(1, 10**6)+(PI/2+F(1, 10**11))*F(182, 4000))+ERR < F(1, 10)


def verify(name, columns, rows):
    with Path(__file__).resolve().with_name(name).open(newline="") as source:
        table = csv.reader(source)
        assert next(table) == columns.split()
        for j, row in enumerate(rows, 2):
            got = next(table)
            assert got == [str(x) for x in row], (name, j, row, got)
        assert next(table, None) is None


def audit(details):
    constants()
    polys = angle_polynomials(PROFILE)
    angles(polys)
    derivatives()
    cells, _ = data(polys, END)
    tests = [[1, 0, 56700, *cells, *common()]]
    short = angle_polynomials((63*10**10, 0, -10**11))
    controls, misses = [], []
    for degree in (0, 10, 20, 30, 35, 36, 40, 45, 50, 60, 70):
        values, slope = data(short, degree*PI/360)
        assert min(abs(1000*slope-109), abs(1000*slope-250)) > 1000*ERR
        passed = int(109 <= 1000*slope <= 250)
        controls.append([degree, *values, passed])
        if passed != int(degree < 45):
            misses.append(degree)
    verify("tests.csv", "profile start end U V D high low", tests)
    verify("controls.csv", "degrees U V D passes", controls)
    if details:
        print("505 certified half-separations from 0 to 28.35 degrees")
        print("505 endpoint slope in billionths rounded down", cells[2])
        print("505 passing three-term slope controls", sum(row[-1] for row in controls))
    print("505 checked", len(tests), "continuous interval and", len(controls), "controls")
    print("505 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
