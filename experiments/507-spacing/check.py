"""507. Independent integrated Taylor remainder via chord interpolation."""
import argparse
import ast
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, comb
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
DRIVER = ROOT/"spacing.py"
B = 10**9
FIELDS = ("nmin e_milli d_milli degrees left right lambda_left lambda_right "
          "upper slack").split()


def constants():
    # Machin formula with adjacent arctangent partial sums.
    def atan(d):
        return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(24))

    pi = 16*atan(5)-4*atan(239)
    assert 20*Q(1, 5**49) < Q(1, 10**26)
    assert Q("3.14159265") < pi-Q(1, 10**26) < pi+Q(1, 10**26) < Q("3.14159266")
    assert Q("2.23606797")**2 < 5 < Q("2.23606798")**2
    beta = Q("3.14159265")*(3-Q("2.23606798"))/2
    beta_hi = Q("3.14159266")*(3-Q("2.23606797"))/2
    R = Q(5, 2)
    assert beta/2 > Q(".59998") and Q("3.14159265")-beta_hi > Q("1.502")
    assert Q("2.9999") < R*beta and R*beta_hi < 3
    assert Q("7.853981") < R*Q("3.14159265") < R*Q("3.14159266") < Q("7.853983")
    assert Q("3.14159266")/(2*Q("1.57")**2) < Q(".638")
    assert 1/(R*R*Q(".222")) < Q(".721")
    cost = (Q("1.001")*Q("2.75")**3/6+Q("2.751")*Q("1.97")
            +Q(".43")*Q("5.5")+3*Q("5.501"))
    assert 81005+cost < 81100
    assert 2*81100*Q(".638")+Q("5.5")/4 < 104000
    assert 2*Q(".721")*Q(".638") < Q(".921")
    assert Q(1, 4)+Q(1, 4)**3 == Q(17, 64)
    assert Q(1, 4)+6*Q(1, 4)**3 == Q(11, 32)


def read_points():
    tree = ast.parse(DRIVER.read_text())
    item, = [x.value for x in tree.body if isinstance(x, ast.Assign)
             and x.targets[0].id == "WITNESSES"]
    return ast.literal_eval(item)


def integral(terms):
    # Each term contributes c*(x-t)_+^degree to K(t).
    cuts = sorted({Q(0), *(x for c, x, degree in terms)})
    result = Q(0)
    for p, r in zip(cuts, cuts[1:]):
        # Expand each power into monomials over this interval.
        a = [Q(0)]*4
        for c, x, degree in terms:
            if x < r:
                continue
            for j in range(degree+1):
                a[j] += c*(-1)**j*comb(degree, j)*x**(degree-j)
        size = ceil((r-p)*20)
        step = (r-p)/size
        last_y = last_yy = None
        for i in range(size+1):
            t = p+i*step
            y = abs(a[0]+t*(a[1]+t*(a[2]+t*a[3])))
            yy = abs(2*a[2]+6*t*a[3])
            if i:
                # The L1 chord interpolation error on a piece of
                # length s is <= s³ times max(abs(K''))/12.
                result += step*((y+last_y)/2+step**2*max(yy, last_yy)/12)
            last_y, last_yy = y, yy
    return result


def envelope(entry):
    h, lam, mu, nu, coeff = entry
    S = Q(7853982, 10**6)
    l, m, n = [Q(z, B) for z in (lam, mu, nu)]
    assert l >= 0
    # Linear combination of values, derivatives and integrals.
    # Order -1 means integration from zero to x.
    w = [(-1, S, -m), (1, S, -n)]
    for x in [3-Q(h, 1000), 3+Q(h, 1000)]:
        assert 0 < x < S
        w.extend([(-1, x, Q(1, 2)), (0, x, l/2)])
    charge = (abs(m)+abs(n))/4000000+(1+l)/40000
    for px, order, z in coeff:
        assert 0 <= Q(px, 4) <= S and order in range(3)
        w.append((order, Q(px, 4), -Q(z, B)))
        charge += Q(abs(z), B)*(Q(1, 4), Q(1, 4), Q(17, 64))[order]
    # Actions on 1 and x²/2. The first derivative at zero vanishes.
    const = sum(c*{0: 1, -1: x}.get(order, 0) for order, x, c in w)
    terms = [(c/(1, 1, 2, 6)[2-order], x, 2-order) for order, x, c in w]
    quadratic = sum(c*x**d for c, x, d in terms)
    return charge+abs(const)/4+abs(quadratic)*17/64+integral(terms)*11/32


def certify(points):
    # Verify geometry and spacing allowances independently.
    h = [Q(t[0], 1000) for t in points]
    assert sorted(set(h)) == h and h[-1] >= 75*Q("3.14159266")/144
    limits = [envelope(pt) for pt in points]
    l = [Q(t[1], B) for t in points]
    for ceiling, noise, d, degrees, forecast in [
            (7, 100, 81, 64, 65), (10, 100, 107, 60, 60),
            (10, 50, 153, 44, 50), (7, 0, 173, 37, 45),
            (10, 0, 199, 27, 35), (7, 100, 0, 67, 90)]:
        assert degrees <= forecast
        minimum = 10**ceiling
        lower = Q(d, 1000)
        assert lower+Q(104000)*Q(5, 2*minimum)+Q(".921")*Q(noise, 1000) <= Q(".2")
        angle = degrees*Q("3.14159265")/144
        i0 = max(i for i, x in enumerate(h) if x <= angle)
        for i in range(i0, len(h)-1):
            u, v = l[i:i+2]
            if d == 0:
                assert u == v == 0
            gap = h[i+1]-h[i]
            interp = (16+17*max(u, v))*gap**2/512+gap*abs(u-v)/16
            top = max(limits[j]-l[j]*lower for j in (i, i+1))
            cut = ceil(B*(Q(35, 400000000)+interp+top))
            yield [minimum, noise, d, degrees, points[i][0], points[i+1][0],
                   points[i][1], points[i+1][1], cut, 599980000-cut]


def compare(name, expected):
    with (ROOT/name).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == FIELDS
        assert [list(map(int, r)) for r in data] == expected


def verify(write, details):
    constants()
    verified = list(certify(read_points()))
    if write:
        with (ROOT/"controls.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(verified)
    compare("controls.csv", verified)
    sys.dont_write_bytecode = True
    spec = spec_from_file_location("joint", DRIVER)
    calc = module_from_spec(spec)
    spec.loader.exec_module(calc)
    direct = list(calc.results())
    compare("tests.csv", direct)
    assert len(direct) == len(verified)
    for r, v in zip(direct, verified):
        assert r[:-2] == v[:-2]
        assert min(r[-1], v[-1]) > 0, (r, v)
    if details:
        for deg in (64, 60, 44, 37, 27, 67):
            rows = [v[-1] for v in verified+direct if v[3] == deg]
            print(deg, "degrees, worst slack in billionths", min(rows))
    print("507 verified", len(verified), "joint intervals on both routes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    verify(args.write, args.details)
