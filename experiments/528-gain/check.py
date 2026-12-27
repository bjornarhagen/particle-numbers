"""528. Replay from the proposed integer witnesses using cosine polynomials."""
import argparse
import ast
import csv
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial, isqrt
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent


def load_bounds():
    local = ROOT/"replay505.py"
    path = local if local.exists() else ROOT.parent/"505-overlap"/"check.py"
    spec = spec_from_file_location("cosine505", path)
    checker = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(checker)
    finally:
        sys.dont_write_bytecode = saved
    return checker


def lists():
    nodes = ast.parse((ROOT/"gain.py").read_text()).body
    item, = [x for x in nodes if isinstance(x, ast.Assign)
             and getattr(x.targets[0], "id", "") == "PROFILE"]
    a = ast.literal_eval(item.value)
    assert len(a) == 56 and all(isinstance(v, int) for v in a)
    return a


old = load_bounds()
Z, PI = old.Z, old.PI
UNIT = 10**12
EPS = F(1, 10**46)


def exp(x):
    assert 0 <= x < 3
    t = ans = Z
    v = (x*Z)//1
    for i in range(1, 161):
        t = t*v//(i*Z)
        ans += t
    return F(ans, Z)


def check_profile(a):
    # Bounds on the four phase derivatives and their first two
    # angular derivatives at the largest allowed amplitude.
    limits = ((460, 860, 2600), (350, 1050, 5800),
              (420, 2300, 26000), (930, 10400, 194000))
    cap = F(1)
    for i, row in enumerate(limits):
        for j, upper in enumerate(row):
            moment = sum(abs(c)*m**(i+j) for m, c in enumerate(a, 1))
            assert moment*cap*F(2, 5)**(i+1) < upper*10**9
    v, w, t, u = [[F(x, 1000) for x in row] for row in limits]
    def product(x, y):
        return (x[0]*y[0], x[1]*y[0]+x[0]*y[1],
                x[2]*y[0]+2*x[1]*y[1]+x[0]*y[2])
    vv = product(v, v)
    curvature = max(v[2], vv[2]+w[2],
                    3*product(v, w)[2]+t[2]+product(vv, v)[2],
                    product(vv, vv)[2]+4*product(v, t)[2]+3*product(w, w)[2]
                    +u[2]+6*product(vv, w)[2])
    n = 8000
    assert curvature*F(22, 7)**2/(8*n*n) < F(1, 100000)
    p = old.combine(a)
    g = old.derivative(p)
    h = old.derivative(g)
    j = old.derivative(h)
    for i in range(n+1):
        x = old.cos(PI*i/n)
        ss = Z-x*x//Z
        v, w, t, u = (old.poly(row, x) for row in (p, g, h, j))
        # b and d omit the common sine, restored by ss on squaring.
        den = UNIT
        q = 2*v//(5*den)
        b = -4*w//(25*den)
        c = 8*(ss*t-x*w)//(125*Z*den)
        d = 16*(Z*w+3*x*t-ss*u)//(625*Z*den)
        aa, bb = q*q//Z, ss*b*b//(Z*Z)
        v3 = c-q*aa//Z
        v4 = (aa*aa-4*q*c)//Z-3*bb
        w4 = d-6*aa*b//Z
        results = aa, aa*aa//Z+bb, (9*aa*bb+v3*v3)//Z, (v4*v4+ss*w4*w4//Z)//Z
        assert max(results)*10**12 < 249979**2*Z
    assert F(1, 4)**8 + 36*F(1, 4)**6 < F(1, 10)**2


def sqrt(x):
    return F(isqrt((x*Z**2)//1), Z)


def quantize(x, digits=9, up=False):
    s = -1 if up else 1
    a, b = [((s*x+d*EPS)*10**digits)//1 for d in (1, -1)]
    assert a == b
    return s*a


MARK = PI*5/4
LIGHT = 1/exp(MARK/2)
R = F(5, 2)


def recover(n, milli, a, b, extra):
    k = F(2*n, 5)
    u = 1/sqrt(k)
    assert 3**161*Z*21 < factorial(161)
    assert F(".14") < LIGHT-EPS and LIGHT+EPS < F(".141")
    assert (PI/2-MARK/4)/(1+1/(4*k))-EPS > F(".58")
    assert (2*PI+MARK/4)/(1-1/(4*k))+EPS < F("7.5")
    assert k*(exp(1/(25*k))-1)+EPS < F(".041")
    assert 2*exp(1/(25*k))+EPS < F("2.00001")*(1-8/k-2/k**2)
    for delta, cap in [(4-MARK, F("3.78")), (F("7.5")/k, a),
                       (F("6.4")/k+90*u, b)]:
        assert MARK+delta <= 4
        assert F("4.01")*u+F("2.00001")*exp((MARK+delta)/2)/sqrt(R**3)+EPS < cap
    assert MARK+F("8.4")/k+90*u+EPS < 4
    assert F(".08")+F("3.78")*u < F(".58")
    low = PI/(1+1/(4*k))-2*a*u
    high = 2*PI/(1-1/(4*k))+2*a*u
    assert F("3.137") < low-EPS and high+EPS < F("6.288")
    assert low/2-high**2/(8*k)-EPS > F("1.568")
    assert high/2+EPS < F("3.145")
    assert high+F(".08")+a*u+EPS < F("6.4")
    lengths = [(F("19.8"), F("3.145")), (F("21.14"), F("2.81")+F("1.2576")/k)]
    for length, deficit in lengths:
        assert sqrt(400*PI/deficit)-u-EPS > length
        assert PI*k/(k+F(".25"))-(a+b)/(k*length)-EPS > F("3.14")
    assert sqrt(400*PI/F("1.568"))+EPS < F("28.32")
    assert F("28.32")*PI*k/(k-F(".25"))+EPS < 90
    assert (F("6.288")*F(".4")+F("6.4")/4)/k+a*u+EPS < extra
    assert (1+F(".4")/k)*high+F("5.62")+EPS < 4*PI
    slope = (a+b)*(4*k+1)/(F("12.56")*k)
    drift = (F("6.4")/k+45*u)/4
    assert slope/F("19.8")+drift+EPS < F(".15")
    spacing = slope/F("21.14")+drift
    phase = F(milli, 1250)+extra
    # Remove the T/4 term of the joint and parity cuts separately.
    rest = (F(268, 100)-F(15394029, 10**7)-F(1366614, 10**7))/4-F(110005, 10**6)
    even = F("5.62")-PI*29/16+rest-phase
    joint = -PI/16+rest-phase+F(12772585, 10**7)*(F(".2")-spacing)
    assert min(even, joint) > EPS and (phase*10**9).denominator == 1
    return (n, milli, quantize(spacing, up=True), int(phase*10**9),
            quantize(even), quantize(joint))


def obstruction(a):
    check_profile(a)
    z = old.derivative(old.combine([F(v, i*i) for i, v in enumerate(a, 1)]))[0]/UNIT
    slope = F(2*old.combine(a)[0], 5*UNIT)
    assert F(".70959") < z < F(".71") and F(".093") < slope < F(".094")
    k = F(4*10**11)
    u = 1/sqrt(k)
    # Rounded bounds give a single certificate for all larger n.
    w = 7*PI/4
    deficit = w*k/(2*k+F(".4"))*(1-w/(4*k))
    assert sqrt(400*PI/deficit)+EPS < F("21.39")
    assert (F("21.39")*PI+(w+F(".10"))*u)/(1-1/(4*k))+EPS < 68
    assert (PI/4-z+F(".107")*(w/k+34*u))*(1+1/(4*k))*R/2+EPS < F(".095")
    assert LIGHT*sqrt((R+1/k)**3)*(F(".107")*F("21.39")*PI/4+300*u)+EPS < 1
    assert F(68**2, 16)+F("2.01") < 300
    assert F(".5") < PI/4-F(".08")-EPS
    assert 1/(5*PI*LIGHT*sqrt(R**3))+EPS < F(".15")
    assert (PI/2-MARK/4)*R/2-EPS > F(".1")
    return z, slope


def fib(i):
    a, b = 0, 1
    for bit in bin(i)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if bit == "1":
            a, b = b, a+b
    return a


def example(n, z, slope):
    k = F(2*n, 5)
    start = PI*7/(4*k+F(".8"))
    ratio = exp(start/2)
    m2 = 400*PI*ratio/(ratio-1)
    m = sqrt(m2)//1
    assert m*m+EPS < m2 < (m+1)**2-EPS
    step = start*4*m/7
    heights = [1/exp((MARK+y)/2) for y in (start, start+step)]
    gains = []
    cost = LIGHT*sqrt((R+1/k)**3/k)*(300+PI*m*(F(".2")-slope)/4)
    for sign in (1, -1):
        count = n+(1-sign)//2
        wave = F(2*count, 5)
        rate = wave+sign*slope
        center = (PI*(F(7, 4)+sign*F(1, 4))-sign*z)/rate
        end = center+m*PI/rate
        # Center the shifts of the two linearized peaks around zero.
        log_gain = (center+end-2*start-step)/4
        gains.append(count*abs(log_gain))
        for b, y in zip(heights, (center, end)):
            for edge in (-1, 1):
                t = MARK+y+edge*F(68**2, 8)/(k*k)
                h = (1-edge*2/wave**2)/exp(t/2-log_gain)
                assert abs(b-h)*sqrt(F(count)**3)+EPS < cost
    assert max(gains)+EPS < F(".095") and cost+EPS < 1
    return (n, m, *(quantize(b, 40) for b in heights), quantize(z),
            quantize(slope), quantize(max(gains), up=True), quantize(cost, up=True))


def compare(filename, fields, rows):
    with (ROOT/filename).open(newline="") as file:
        assert list(csv.reader(file)) == [fields.split()]+[list(map(str, row)) for row in rows]


def replay(verbose):
    tests = [recover(10**7, 60, F("3.62"), F("3.7"), F(".002")),
             recover(10**10, 75, F("3.61"), F("3.62"), F(".000060"))]
    z, slope = obstruction(lists())
    controls = []
    for p in (12, 14, 16):
        i = next(i for i in range(3, 100, 3) if fib(i) > 10**p)
        assert fib(i-3) <= 10**p and fib(i+1) > fib(i)+1
        controls.append(example(fib(i), z, slope))
    compare("tests.csv", "n c spacing phase even joint", tests)
    compare("controls.csv", "n m b bprime Z D gain cost", controls)
    if verbose:
        print("528 margins in billionths", [r[-2:] for r in tests])
        print("528 largest gain and noise costs in billionths",
              max(r[-2] for r in controls), max(r[-1] for r in controls))
    print("528 checked", len(tests), "recovery floors and", len(controls), "controls")
    print("528 targets still open", [".090 obstruction"] if controls[0][-2] > 90000000 else [])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
