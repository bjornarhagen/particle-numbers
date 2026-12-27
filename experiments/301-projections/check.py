"""301. Scalar transfer on each edge and exact real polynomial pairs."""
import argparse
import csv
from fractions import Fraction as F
from math import cos, pi, prod, sin, sqrt
from pathlib import Path

BASE = Path(__file__).resolve().parent
TOL = 1e-10


def load(name, header):
    with (BASE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        return list(reader)


def signal(size, q, eta, n, ripple):
    # Take differences analytically before evaluating any direction.
    h = pi/size
    steps = [2*(n*h + ripple*sin(3*h)*cos((2*j+1)*3*h) - (-1)**j*eta)
             for j in range(size)]
    p = 1/q
    z = prod(complex(1-p+p*cos(y), p*sin(y)) for y in steps)
    modulus = prod(sqrt(max(0, 1-4*p*(1-p)*sin(y/2)**2)) for y in steps)
    assert abs(modulus-abs(z)) < TOL
    if n == 0 and ripple == 0:
        assert abs(z-(1-4*p*(1-p)*sin(eta)**2)**(size//2)) < TOL
    if (size, q, eta, abs(n), ripple) == (12, 3, 0, 4, 0):
        assert abs(z-1/729) < TOL
    roots = [complex(cos(2*pi*j/q), sin(2*pi*j/q)) for j in range(q)]
    target = roots[n%q]
    distance = min((abs(z-other)**2-abs(z-target)**2)/(2*abs(other-target))
                   for other in roots if other != target)
    status = ("U" if abs(distance) <= TOL else "B" if abs(distance-.01) <= TOL
              else "S" if distance > .01 else "C" if distance > 0 else "X")
    short = max(map(abs, steps)) < pi
    if q == 2:
        assert abs(z-target*prod(cos(y/2) for y in steps)) < TOL
        if short:
            assert status != "X"
            maximum = cos(n*h)**size
            assert abs(z) <= maximum+TOL
            if not ripple and not eta:
                assert abs(abs(z)-maximum) < TOL
    budget = n*n+9*ripple/2
    bound = p*(1-p)*(2*pi*sqrt(budget/size)+2*eta*sqrt(size))**2/2
    assert abs(z-target) <= bound+TOL
    return abs(z), status, bound+.01 < sin(pi/q), short


def contrast(details, tests):
    rows = load("contrast.csv", "N q eta min max correct unclear safe boundary sufficient short codes")
    pending = {(n, q, e) for n in (12,48,192,768,3072) for q in (2,3,5) for e in (0,1/16)}
    for a, b, c, low, high, correct, unclear, safe, boundary, enough, short, codes in rows:
        n, q, eta = int(a), int(b), float(c)
        pending.remove((n,q,eta))
        signal(n,q,eta,0,0)
        trials = [signal(n,q,eta,turn,ripple)
                  for ripple in (0,1) for turn in (-4,1,4,7,13)]
        sizes, flags, certified, local = zip(*trials)
        assert "".join(flags) == codes, (n,q,eta,flags,codes)
        assert abs(float(low)-min(sizes)) < TOL and abs(float(high)-max(sizes)) < TOL
        assert list(map(int,(correct, unclear, safe, boundary, enough, short))) == [
            10-codes.count("X")-codes.count("U"), codes.count("U"),
            codes.count("S"), codes.count("B"), sum(certified), sum(local)]
        tests[n,q,eta] = all(not ok or code == "S" for ok,code in zip(certified, flags))
        if n == 3072 and not eta:
            tests["dense",q] = all(certified) and codes == "S"*10
        if n == 192 and q == 2 and eta:
            tests["medium"] = codes[:3]+codes[5:8] == "S"*6
        if n == 3072 and q == 2 and eta:
            tests["attenuation"] = codes == "C"*10
        if details:
            print(n,q,eta,codes,"min",low,"max",high)
    assert not pending


def multiply(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def evaluate(poly, x):
    result = F(0)
    for c in reversed(poly):
        result = result*x+c
    return result


def imaginary(poly, height):
    square = -height*height
    return evaluate(poly[::2], square), height*evaluate(poly[1::2], square)


def polynomial_cases(details):
    rows = load("controls.csv", "N m j separation")
    assert len(rows) == 10
    for n, (size, m, j, difference) in enumerate(rows, 3):
        m, j = int(m), int(j)
        assert int(size) == n and m == n//2-1 and 0 <= j <= 80
        if n%2:
            f0 = [0, F(-2,5), -1, F(-2,5)]
            roots = [0, F(-1,2), -2]
        else:
            f0 = [0, F(-3,5), F(-11,10), F(-3,5), F(-1,10)]
            roots = [0, -1, -2, -3]
        r = 4
        while len(f0) <= n:
            f0 = multiply(f0, [F(r*r,r*r+1), 0, F(-1,r*r+1)])
            roots.extend((r, -r))
            r += 1
        assert len(f0) == n+1 and all(evaluate(f0,x) == 0 for x in roots)
        heights = [F(1)] + [F(k,k+2) for k in range(1, m+1)]
        perturb = [1]
        for h in heights:
            perturb = multiply(perturb, [h*h,0,1])
        perturb.extend([0]*(n+1-len(perturb)))
        edges = [x+y for x in roots for y in (F(-1,8),F(1,8))]
        ratios = [abs(evaluate(perturb,x)/evaluate(f0,x)) for x in edges]
        assert max(ratios) < 2**j
        if j:
            assert max(ratios) >= 2**(j-1)
        plus, minus = [[c+d*F(sign,2**j) for c,d in zip(f0,perturb)] for sign in (1,-1)]
        assert plus[0] > 0 > minus[0]
        for poly in (plus, minus):
            assert imaginary(poly,1) == (1,0)
            assert all(evaluate(poly,x-F(1,8))*evaluate(poly,x+F(1,8)) < 0 for x in roots)
        for h in heights:
            assert imaginary(plus,h) == imaginary(minus,h)
        next_height = F(m+1,m+3)
        x,y = imaginary(plus,next_height)
        u,v = imaginary(minus,next_height)
        assert y == v and abs(x-u) == F(difference) > 0
        if details:
            print(n, "sites", m, "matching settings, j", j, "new gap", float(abs(x-u)))


def check(details):
    tests = {}
    contrast(details, tests)
    polynomial_cases(details)
    print("301 verified 300 projections and 10 polynomial pairs. Failed predictions",
          [case for case,ok in tests.items() if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
