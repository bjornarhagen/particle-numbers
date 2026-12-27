"""511. Independent moment and chord-error verification."""
import argparse
import ast
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, comb, factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
DRIVER = ROOT/"margin.py"
B = 10**9
FIELDS = "left right lambda_left lambda_right upper slack control control_slack".split()
C = Q(27, 200)
S = Q("7.853982")


def constants():
    def atan(m):
        return sum(Q((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(40))

    pi = 4*(atan(2)+atan(3))
    assert Q("3.14159265") < pi < pi+8*Q(1, 2**81) < Q("3.14159266")
    assert Q("2.23606797")**2 < 5 < Q("2.23606798")**2
    assert (pi*(3-Q("2.23606798"))/4) > Q(".59998")
    assert 3-Q(".0001") < 5*pi*(3-Q("2.23606798"))/4
    assert 5*(pi+8*Q(1, 2**81))*(3-Q("2.23606797"))/4 < 3
    assert S-Q(".000001") < Q(5, 2)*pi < S+Q(".000001")
    assert sum(Q(-3, 2)**j/factorial(j) for j in range(20)) > Q(".22313")
    k = 4000000
    assert pi*k/(2*k+Q(".5"))-Q(".188")/k > Q("1.57079")
    assert Q("3.14159266")/(2*Q("1.57079")**2) < Q(".63663")
    error = Q("1.27326")*(Q(2740, k)+Q(".016")/Q(".22313"))+Q("1.375")/k
    assert Q(".2")-error > Q(".1078")
    assert 36*Q(".2")**4*Q(17, 32)*Q(".05") < Q(".04")**2


def derivative():
    # Positive coefficient. Bound by a mesh in |d|, using even the
    # weaker derivative bound from |d''| <= 17/64 here.
    for i in range(1500, 2500):
        delta = 6*Q(i+1, 10000)**2-C
        assert delta**2*Q(17, 32)*Q(2500-i, 10000) < Q(1, 2500)
    # Negative coefficient. Subdivide the speed as needed. The
    # rectangle proof uses rational squares, not rounded square roots.
    for i in range(150):
        x = Q(i, 1000)
        high = x+Q(1, 1000)
        coeff = C-6*x*x
        offset = high**4+Q(17, 16)*high
        queue = [(Q(0), Q(1, 4))]
        while queue:
            a, b = queue.pop()
            margin = Q(".27")-coeff*b
            real = max(0, 3*a*a-offset)
            if margin**2+real**2 > Q(1, 16):
                continue
            assert b-a > Q(1, 4096)
            queue.extend([(a, (a+b)/2), ((a+b)/2, b)])


def witnesses():
    for node in ast.parse(DRIVER.read_text()).body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "WITNESSES":
            return ast.literal_eval(node.value)
    raise AssertionError("missing weights")


def evaluate(coefficients, x):
    y = Q(0)
    for a in reversed(coefficients):
        y = x*y+a
    return y


def envelope(item):
    h, l, m, n, points = item
    a, b = 3-Q(h, 100000), 3+Q(h, 100000)
    L, M, N = [Q(i, B) for i in (l, m, n)]
    assert 0 < a < b < S and L >= 0
    samples = [(Q(i, 40), Q(c, B)) for i, c in points]
    assert all(0 <= x <= S for x, u in samples)
    cuts = sorted({Q(0), a, b, S, *(x for x, u in samples)})
    charge = abs(3+L-M*S-sum(u for x, u in samples))/4
    charge += sum(abs(u) for x, u in samples)/4
    charge += Q(".000025")*(1+L)+Q(".00000025")*(abs(M)+abs(N))
    # Remainder from one last unexpanded first derivative.
    rem = C**8*8**17/(4*factorial(17))
    assert rem < Q(".000000175")
    charge += rem*(L+sum(abs(u) for x, u in samples)
                   +(1+abs(M))*Q(8, 18)+abs(N)*Q(17, 8))
    # Build the polynomial in x-t for each translated contribution.
    fun = [Q(0)]*18
    fun[2] = Q(1, 2)
    for j in range(4, 17, 2):
        fun[j] = C*fun[j-2]/(j*(j-1))
    primitive = [Q(0)]+[fun[j]/(j+1) for j in range(17)]
    derivative = [(j+1)*fun[j+1] for j in range(17)]+[Q(0)]
    atoms = [(x, [-u*z for z in fun]) for x, u in samples]
    atoms += [(x, [(y+L*z)/2 for y, z in zip(primitive, fun)]) for x in (a, b)]
    atoms.append((S, [-M*y-N*z for y, z in zip(primitive, derivative)]))
    charge += abs(sum(evaluate(poly, x) for x, poly in atoms))*17/64
    total = Q(0)
    for p, r in zip(cuts, cuts[1:]):
        # Expand around the left endpoint. Bound second derivative
        # on the entire piece and integrate by the chord inequality.
        coef = [Q(0)]*18
        for x, poly in atoms:
            if x < r:
                continue
            for j, v in enumerate(poly):
                if v:
                    for i in range(j+1):
                        coef[i] += v*comb(j, i)*(x-p)**(j-i)*(-1)**i
        width = r-p
        curvature = sum(abs(coef[i])*i*(i-1)*width**(i-2) for i in range(2, 18))
        parts = ceil(80*width)
        step = width/parts
        edges = (abs(coef[0])+abs(evaluate(coef, width)))/2
        area = edges+sum(abs(evaluate(coef, k*step)) for k in range(1, parts))
        total += area*step+width*step**2*curvature/12
    return [charge+price*total for price in (Q(27, 100), Q(11, 32)+C/4)]


def certify(points):
    h = [Q(t[0], 100000) for t in points]
    assert sorted(set(h)) == h
    assert h[0] <= Q("57.9")*Q("3.14159265")/144
    assert h[-1] >= 60*Q("3.14159266")/144
    limits = [envelope(pt) for pt in points]
    l = [Q(t[1], B) for t in points]
    for i in range(len(h)-1):
        u, v = l[i:i+2]
        gap = h[i+1]-h[i]
        interp = (16+17*max(u, v))*gap**2/512+gap*abs(u-v)/16
        row = [points[i][0], points[i+1][0], points[i][1], points[i+1][1]]
        for side in (0, 1):
            top = max(limits[j][side]-l[j]*Q(539, 5000) for j in (i, i+1))
            cut = ceil(B*(Q(35, 400000000)+interp+top))
            row.extend([cut, 599980000-cut])
        yield row


def compare(name, expected):
    with (ROOT/name).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == FIELDS
        assert [list(map(int, r)) for r in data] == expected


def verify(write, details):
    constants()
    derivative()
    verified = list(certify(witnesses()))
    if write:
        with (ROOT/"controls.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(verified)
    compare("controls.csv", verified)
    sys.dont_write_bytecode = True
    spec = spec_from_file_location("margin", DRIVER)
    calc = module_from_spec(spec)
    spec.loader.exec_module(calc)
    direct = list(calc.results())
    compare("tests.csv", direct)
    assert len(direct) == len(verified)
    for r, v in zip(direct, verified):
        assert r[:4] == v[:4]
        assert min(r[5], v[5]) > 0, (r, v)
        if details:
            print("Interval", r[:2], "slack and control in billionths",
                  (r[5], v[5]), (r[7], v[7]))
    print("511 verified", len(verified), "intervals both ways",
          "first control fails", max(direct[0][7], verified[0][7]) < 0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    verify(args.write, args.details)
