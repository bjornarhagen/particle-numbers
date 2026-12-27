"""513. Replay from the proposed integer witnesses using cosine polynomials."""
import argparse
import ast
import csv
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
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
    nodes = ast.parse((ROOT/"mimic.py").read_text()).body
    item, = [x for x in nodes if isinstance(x, ast.Assign)
             and getattr(x.targets[0], "id", "") == "PROFILES"]
    a = ast.literal_eval(item.value)
    assert a[0] == (10**12,) and [len(z) for z in a] == [1, 56, 56, 56]
    assert all(isinstance(x, int) for row in a for x in row)
    return a


old = load_bounds()
Z, PI = old.Z, old.PI
UNIT = 10**12
EPS = F(1, 10**42)
RATE = F(6250001, 10**6)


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
    limits = ((450, 800, 2300), (320, 900, 5000),
              (360, 2000, 27000), (800, 11000, 280000))
    cap = F(500001, 500000)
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
        den = UNIT*500000
        q = 2*500001*v//(5*den)
        b = -4*500001*w//(25*den)
        c = 8*500001*(ss*t-x*w)//(125*Z*den)
        d = 16*500001*(Z*w+3*x*t-ss*u)//(625*Z*den)
        aa, bb = q*q//Z, ss*b*b//(Z*Z)
        v3 = c-q*aa//Z
        v4 = (aa*aa-4*q*c)//Z-3*bb
        w4 = d-6*aa*b//Z
        results = aa, aa*aa//Z+bb, (9*aa*bb+v3*v3)//Z, (v4*v4+ss*w4*w4//Z)//Z
        assert max(results)*10**12 < 249979**2*Z
    assert F(1, 4)**8 + 36*F(1, 4)**6 < F(1, 10)**2


def expressions(a):
    # sin(jt)/j = sin(t) T'_j(cos t)/j².
    angle = old.derivative(old.combine([c*Z//(i*i) for i, c in enumerate(a, 1)]))
    return angle, old.combine(a)


def evaluate(polys, beta):
    t = min(beta, PI-beta)
    x, s = old.cos(t), old.cos(PI/2-t)
    u = F(s*old.poly(polys[0], x), Z**3*UNIT)
    v = F(2*old.poly(polys[1], x), 5*Z*UNIT)
    assert u > F(1, 10)
    return u, v, t


def angle_region(a, polys, lower, upper, cost):
    n = 900 if lower != upper else 1
    # Check both signed bounds after multiplying through by U exp(T/2).
    for j, maximum in enumerate((1100, 2000, 6000)):
        assert sum(abs(v)*i**j for i, v in enumerate(a, 1)) < maximum*10**9
    assert exp(F(9, 4))+EPS < 10
    assert F(112, 1000)*10/RATE*(2+F(5, 2)*F(11, 10)+F(25, 16)*F(11, 10)) + (
        F(1, 5000000)+PI/4*(F(2, 5)+F(4, 5)+PI*F(12, 5)/4)) < 5
    err = F(5, 8)*((upper-lower)/n)**2+EPS
    for j in range(n+1):
        beta = lower+(upper-lower)*j/n
        u, v, t = evaluate(polys, beta)
        assert F(1000001, 10**6)*u-t/2 > err
        gap = u*(cost*exp(5*beta/4)/RATE-F(1, 10**7))
        for sign in (-1, 1):
            assert gap-sign*PI/4*(u/5-t*v/2) > err


def guard():
    assert 21*3**161*Z < factorial(161)
    assert 56**4*F(5, 2)**56 < 10**32
    assert F(10**60, Z) < EPS
    k = 10**23
    assert (F(5, 2)+F(1, k))**2 < RATE and 22*10**18 < k
    assert F(45, 100)*PI/2+EPS < 1
    assert PI+F(1, k) < F(315, 100)*(1-F(1, 4*k))
    z = F(63, 20)
    assert (z*F(1, 10**18)+(z*z/8+F(13, 20)*(1+z*F(13, 20)))/k
            < F(1, 10**16)*(1-F(13, 20*k)))
    assert (F(1001, 1000)*51*10**13/k+F(1, 10**15)+F(30, k)) < F(1, 10**7)
    assert 2+PI*PI/8+PI/10+EPS < 5
    assert PI*103/180+EPS < F(9, 5)
    assert 1/exp(F(451, 200))-EPS > F(104, 1000)


def cost(beta, d):
    return RATE*(PI*abs(d-F(1, 5))/4+F(1, 10**7))/exp(5*beta/4)


def small_region(polys):
    lower = F(0)
    for t in (F(1, 2), F(13, 20), PI/4):
        u, v, _ = evaluate(polys, t)
        assert cost(lower, t*v/(2*u))+EPS < F(1, 10)
        lower = t
    assert t/(5*u)*(1+F(1, 10**18))+EPS < F(223, 1000)
    p, q, r, s = [F(223, 1000)*F(2, 5)**j for j in range(4)]
    assert max(p, p*p+q, 3*p*q+r+p**3,
               p**4+4*p*r+3*q*q+s+6*p*p*q) < F(1, 4)


def cell(x):
    data = [(y*10**9)//1 for y in (x-EPS, x+EPS)]
    assert data[0] == data[1], "rounding open"
    return data[0]


def verify(name, columns, rows):
    with (ROOT/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == columns.split()
        for j, row in enumerate(rows, 2):
            read = next(table)
            assert read == list(map(str, row)), (name, j, row, read)
        assert next(table, None) is None


def audit(details):
    guard()
    profiles = lists()
    one = expressions(profiles[0])
    small_region(one)
    tests, controls, misses = [], [], []
    intervals = ((0, 45000, 100000), (45000, 88590, 100000),
                 (90000, 90000, 112000), (90930, 103000, 100000))
    for no, (lo, hi, budget) in enumerate(intervals, 1):
        a = profiles[no-1]
        vals = expressions(a)
        upper = hi*PI/180000
        if no != 1:
            check_profile(a)
            angle_region(a, vals, lo*PI/180000, upper, F(budget, 10**6))
        u, v, t = evaluate(vals, upper)
        d = t*v/(2*u)
        w = cost(upper, d)
        tests.append((no, lo, hi, budget, cell(u), cell(v), cell(d), -cell(-w)))
        if no == 3 and w > F(105, 1000):
            misses.append("quarter .105")
    for deg in range(10, 91, 10):
        u, v, t = evaluate(one, deg*PI/180)
        peak = t/(5*u)
        d = 0 if deg == 90 else t*v/(2*u)
        w = cost(t, d)
        assert min(abs(4*peak-1), abs(10*w-1)) > 10*EPS
        passes = (peak < F(1, 4), w < F(1, 10))
        controls.append((deg, cell(peak), cell(d) if deg != 90 else 0, -cell(-w), int(all(passes))))
        if passes != (deg <= 60, deg <= 50):
            misses.append(("control", deg))
    verify("tests.csv", "profile start end b U V D cost", tests)
    verify("controls.csv", "degrees derivative D cost passes", controls)
    if details:
        print("513 endpoint costs in billionths", [row[-1] for row in tests])
        print("513 one-term controls passing both tests", [row[0] for row in controls if row[-1]])
    print("513 checked", len(tests), "regions and", len(controls), "controls")
    print("513 missed forecasts or open targets", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
