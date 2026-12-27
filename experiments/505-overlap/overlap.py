"""505. Verify one profile using Fourier sums on a grid with curvature bounds."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


A = (
    728170588934, -12311307369, -112572913858, 22027250131, -3914325926, -21127180588, 11817126258,
    10627033146, 2409247658, 1134264265, -1745642953, 86923203, 688444579, -307418149,
    -100753034, -34397561, 193924770, -92642231, 55938316, -49764415, -57702733,
    6706705, -50124610, 71299886, 63344265, -21547182, -22444270, -11386282,
    2459490, 4966008, -13435766, -4862549, 5881034, 10470978, -3973943,
    -1432861, 162277, -5044083, 2151227, 1065897, 2785228, 3243112,
    -4056659, -1856364, -375645, -504895, -676783, -2217975, 135689,
    -576222, 784102, -1330845, -888171, -314270, -400316, 475170,
)
S = 10**100
R = Q(5, 2)
CAP = Q("1.00001")
PAD = Q(1, 10**60)


def floor(x, scale):
    a, b = ((v*scale)//1 for v in (x-PAD, x+PAD))
    assert a == b, "rounding open"
    return a


def atan(d):
    a = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(100))
    assert Q(1, 201*d**201)*S < 1
    return a


PI = Q(((16*atan(5)-4*atan(239))*S)//1, S)
ALPHA = (3-Q(isqrt(5*S*S), S))/2
BETA = PI*ALPHA
T = R*BETA
THETA = PI*Q(567, 3600)


def rotation(t):
    assert abs(t) <= 4
    x = (t*S)//1
    a = b = S
    for j in range(180, 0, -2):
        a = S-x*x*a//(S*S*j*(j-1))
        b = S-x*x*b//(S*S*j*(j+1))
    return a, x*b//S


def move(w, z):
    a, b = w
    c, d = z
    return (a*c-b*d)//S, (a*d+b*c)//S


def harmonics(step, n):
    z = S, 0
    out = []
    for _ in range(n):
        z = move(step, z)
        out.append(z)
    return out


def fade():
    x = (T*S)//2
    y = S
    for j in range(160, 0, -1):
        y = S-x*y//(S*j)
    return Q(y, S)


def reports():
    fib = [0, 1]
    while len(fib) <= 60:
        fib.append(fib[-1]+fib[-2])
    n, m = fib[60], fib[58]
    k, e, f = n/R, n*ALPHA-m, fade()
    assert k > 4*10**11 and abs(e)*n+PAD < Q(".45")
    assert Q(".223") < f-PAD < f+PAD < Q(".22314")
    kap = 1+5*(1-f)/16-(-1+17*T/32-3*(1-f)/4)/2+Q(1, 16)
    out = []
    for j in (0, 1):
        x = PI*e+BETA/2-j*PI
        b = 1+x/(2*k)+(kap+x*x/8-x/10)/k**2
        assert (-1)**j*(b-1) > PAD
        out.append(floor(f*b, 10**42))
    return out


def checks():
    # Machin truncation costs <21/S and rotations start within 10^8/S
    # by the Taylor tail and inner Horner product bound exp(4).
    # Up to 56 harmonic steps and 8192 moves by unit rotations keep
    # errors below 10^16/S including trims. Allow 10^10 more for sums,
    # products and divisions at bounded arguments. The Fibonacci
    # subtraction uses <10^13 times ALPHA. All these errors fit PAD.
    assert 4**181*S < factorial(181) and 2**161*S < factorial(161)
    assert Q(10**26, S) < PAD
    assert (PI-BETA)*Q(".182")/4+PAD < Q(".09")
    assert Q(".18")/BETA+PAD < Q(".151")
    k = 4*10**11
    assert (14+(1+Q("1.61")/k)*81005)/k < Q(".000001")
    y = Q("2.56")
    assert Q(".04")*y+y*y/8+Q(".65")*(Q(".09")+Q(".65")*y) < 4
    assert (R+Q(1, k))**2 < Q("6.250001")
    budget = Q(".000001")+(PI/2+Q(1, 10**11))*Q(".182")/4
    assert Q(".22314")*Q("6.250001")*budget+PAD < Q(".1")


def uv(coefficients, angle):
    n = len(coefficients)
    angles = harmonics(rotation(angle), n)
    shifts = harmonics(rotation(BETA), n)
    u = v = Q(0)
    for j, (a, (c, _), (x, y)) in enumerate(zip(coefficients, angles, shifts), 1):
        u += Q(a*c*y, 10**12*S*S*j)
        v += Q(a*c*x, 10**12*S*S)/R
    assert u > Q(".3")
    d = BETA*v/(2*u)
    return tuple(floor(t, 10**9) for t in (u, v, d)), d


def verify_angles():
    n = 1024
    shifts = harmonics(rotation(BETA), len(A))
    steps = harmonics(rotation(THETA/n), len(A))
    cur = [(S, 0)]*len(A)
    for _ in range(n+1):
        u = v = 0
        for j, (a, (x, _), (c, s)) in enumerate(zip(A, cur, shifts), 1):
            u += a*x*s//j
            v += a*x*c
        u = Q(u, S*S*10**12)
        v = Q(v, S*S*10**12)/R
        assert Q(".599990") < u-PAD and u+PAD < Q(".69")
        assert BETA*v/2-Q(".109")*u-PAD > Q(".000002") and v+PAD < Q(".14")
        cur = [move(z, step) for z, step in zip(cur, steps)]
    # Convex combinations of endpoints cost at most Mh²/8 for
    # second derivative bound M. Fill in both U and V between nodes.
    for j in (1, 2):
        total = sum(abs(a)*i**j for i, a in enumerate(A, 1))
        bound = Q(total, 10**12)/R**(j-1)
        assert bound*(THETA/n)**2/8+PAD < Q(".000001")
    assert (BETA/2+Q(".09")/10**11)/Q(".599989")+PAD < CAP
    assert BETA*Q(".140001")/(2*Q(".599989"))+PAD < Q(".25")


def verify_phase():
    # Interpolate the two real components of each normalized derivative,
    # i.e. after removing exp(i psi). Bound the second angular derivative
    # of each component by formal differentiation with nonnegative bounds.
    n = 8192
    def bound(order, more):
        num = sum(abs(a)*i**(order-1+more) for i, a in enumerate(A, 1))
        return CAP*Q(num, 10**12)/R**order

    def curvature(term):
        v, first, second = 1, 0, 0
        for j in map(int, term):
            a, b, c = (bound(j, m) for m in range(3))
            v, first, second = v*a, first*a+v*b, second*a+2*first*b+v*c
        return second
    for terms in (((1, "1"),), ((1, "11"), (1, "2")),
                  ((3, "12"), (1, "3"), (1, "111")),
                  ((1, "1111"), (4, "13"), (3, "22"), (1, "4"), (6, "112"))):
        m = sum(f*curvature(s) for f, s in terms)
        assert m*(PI/n)**2/8+PAD < Q(".00001")

    steps = harmonics(rotation(PI/n), len(A))
    cur = [(S, 0)]*len(A)
    r = [(CAP*S/(10**12*R**j))//1 for j in range(1, 5)]
    for _ in range(n+1):
        z0 = z1 = z2 = z3 = 0
        for j, (q, (x, y)) in enumerate(zip(A, cur), 1):
            z0 += q*x
            z1 -= q*j*y
            z2 -= q*j*j*x
            z3 += q*j*j*j*y
        a, b, c, d = [z*t//S for z, t in zip((z0, z1, z2, z3), r)]
        aa = a*a//S
        components = ((0, a), (-aa, b), (-3*a*b//S, c-aa*a//S),
                      ((aa*aa-4*a*c-3*b*b)//S, d-6*aa*b//S))
        # Even after allowing 10^-60 for the trims this is below .24998.
        assert all((u*u+v*v)*10**12 < 249979**2*S*S for u, v in components)
        cur = [move(z, step) for z, step in zip(cur, steps)]
    # Decreasing the scale to t*CAP preserves the .25 upper bound.
    assert Q(".25")**8+36*Q(".25")**6 < Q(".1")**2
    assert 2*Q(".1") < Q(".25")


def write(name, fields, rows):
    with Path(__file__).resolve().with_name(name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    checks()
    verify_angles()
    verify_phase()
    cells, _ = uv(A, THETA)
    tests = [(1, 0, 56700, *cells, *reports())]
    baseline = (630000000000, 0, -100000000000)
    controls, misses = [], []
    for deg in (0, 10, 20, 30, 35, 36, 40, 45, 50, 60, 70):
        cells, d = uv(baseline, PI*deg/360)
        assert min(abs(d-Q(".109")), abs(d-Q(".25"))) > PAD
        ok = int(Q(".109") <= d <= Q(".25"))
        controls.append((deg, *cells, ok))
        if ok != (deg <= 40):
            misses.append(("control", deg))
    write("tests.csv", "profile start end U V D high low", tests)
    write("controls.csv", "degrees U V D passes", controls)
    print("505 certified 0 through 56.7 degrees and checked", len(controls), "controls")
    print("505 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
