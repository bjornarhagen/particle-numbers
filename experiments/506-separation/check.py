"""Replay the separation certificate by local integration and phase polynomials."""

import argparse
import ast
import csv
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = 1 << 205
SCALE = 10**9
FREQ = Q(2, 5)
N = 32


def coefficients():
    # Read only the two witness vectors, without running the driver.
    source = ast.parse((HERE/"separation.py").read_text())
    data = {v.targets[0].id: ast.literal_eval(v.value)
            for v in source.body if isinstance(v, ast.Assign)
            and v.targets[0].id in ("CERTIFICATE", "PROFILE")}
    knots = data["CERTIFICATE"]
    profile = data["PROFILE"]
    assert len(knots) == 104 and len(profile) == 12
    return [Q(x, 10**10) for x in knots], [Q(x, 10**9) for x in profile]


def integral(v):
    # Direct Bernstein coordinates of a cubic via endpoint tangents.
    # Quadratics use endpoints and their common tangent intersection.
    def value(x):
        return sum(a*x**j for j, a in enumerate(v))

    def deriv(x):
        return sum(j*a*x**(j-1) for j, a in enumerate(v) if j)

    n = len(v)-1
    assert n in (2, 3)
    total = 0
    for i in range(N):
        l, r = Q(i, N), Q(i+1, N)
        b = [value(l), value(l)+deriv(l)/(n*N), value(r)]
        if n == 3:
            b.append(value(r)-deriv(r)/(n*N))
        total += sum(map(abs, b))
    return total/((n+1)*N)


def weight(v):
    lam = v[0]
    assert 0 < lam < 1
    co = v[1:53]
    nodes = [0]+[(a+b)/2 for a, b in zip(co, co[1:])]+[0]
    slopes = [20*co[0]]+[10*(b-a) for a, b in zip(co, co[1:])]+[-20*co[-1]]
    edge = abs(slopes[0])+abs(slopes[-1])
    q = [0]+v[53:]+[0]
    total = edge
    for i in range(52):
        a, b = nodes[i], slopes[i]/10
        c = nodes[i+1]-a-b
        assert 10*(b+2*c) == slopes[i+1]
        # Q' + K constant. Recover Q by integrating the nonconstant
        # terms and matching left and right endpoints.
        t = q[i+1]-q[i]+b/20+c/30
        A = a+10*t
        qarea = integral([Q(q[i]), t, -b/20, -c/30])
        B = [a-10*t, 2*b, 2*c]
        rem = [3*z/64 for z in B]
        rem[0] += int(i < 30)-lam-10*(slopes[i+1]-slopes[i])
        total += (qarea+integral(rem)+integral(B)/64+abs(A))/10
    return total, lam


def add(*terms):
    out = [Q(0)]*max(map(len, terms))
    for p in terms:
        for j, a in enumerate(p):
            out[j] += a
    return out


def scale(c, f):
    return [c*x for x in f]


def mul(f, g):
    out = [Q(0)]*(len(f)+len(g)-1)
    for i, u in enumerate(f):
        if u:
            for j, v in enumerate(g):
                if v:
                    out[i+j] += u*v
    return out


def deriv(f):
    return [i*x for i, x in enumerate(f) if i]


def check_norms(cos):
    # Write the slope as h(z), z=cos(theta). With p=sin(theta),
    # its first three spatial derivatives are p*a, b, p*d.
    last, cur = [1], [0, 1]
    h = [Q(0)]
    for j in range(1, 24):
        if j % 2:
            h = add(h, scale(cos[j//2], cur))
        last, cur = cur, add([0]+scale(2, cur), scale(-1, last))
    p2 = [1, 0, -1]
    a = scale(-FREQ, deriv(h))
    b = scale(FREQ, add([0]+a, scale(-1, mul(p2, deriv(a)))))
    d = scale(-FREQ, deriv(b))
    h2, a2 = mul(h, h), mul(p2, mul(a, a))
    real4 = add(scale(-1, mul(h, b)), scale(Q(-3, 4), a2))
    for j in range(1, 5):
        for i in range(1, j+1):
            r = [Q(comb(i, m), comb(j, m)) if i >= m else Q(0) for m in range(5)]
            if j == 1:
                norm = h2
            elif j == 2:
                norm = add(scale(r[1]**2, a2), scale(r[2]**2/16, mul(h2, h2)))
            elif j == 3:
                im = add(scale(r[1], b), scale(-r[3]/16, mul(h2, h)))
                norm = add(mul(im, im), scale(9*r[2]**2/16, mul(h2, a2)))
            else:
                re = add(scale(r[2], real4), scale(r[4]/64, mul(h2, h2)))
                im = add(scale(r[1], d), scale(-3*r[3]/8, mul(h2, a)))
                norm = add(mul(re, re), mul(p2, mul(im, im)))
            assert all(x == 0 for x in norm[1::2])
            verify_maximum(norm[::2])


def verify_maximum(poly):
    # Polynomial in z^2 on [0,1]. Check 9999/10000 - polynomial
    # by positivity of local coefficients in the Bernstein basis.
    n = len(poly)-1
    den = lcm(10000, *(x.denominator for x in poly))
    v = [-int(x*den) for x in poly]
    v[0] += 9999*(den//10000)
    w = [sum(comb(n-j, i-j)*v[j] for j in range(i+1)) for i in range(n+1)]
    common = lcm(*(comb(n, j) for j in range(n+1)))
    stack = [([x*(common//comb(n, j)) for j, x in enumerate(w)], 0)]
    while stack:
        row, depth = stack.pop()
        if min(row) > 0:
            continue
        assert depth < 25 and row[0] > 0 and row[-1] > 0
        for seq in (row, row[::-1]):
            left = [sum(comb(j, i)*seq[i] for i in range(j+1)) << (n-j)
                    for j in range(n+1)]
            stack.append((left, depth+1))

def constants():
    def arctan(n):
        return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(126))
    pi = Q(4*((arctan(2)+arctan(3))*S//1), S)
    return pi, pi*(3-Q(isqrt(5*S*S), S))/2


def cosine(arg, pi):
    # Use the alternating cosine series after reduction to [-pi,pi].
    # At these angles the input and period errors are <10^-56,
    # the Taylor tail < 4^101/101!, the sum of rounding effects
    # below 51 exp(4)/S. A 10^-38 guard more than covers the result.
    x = arg - 2*pi*((arg+pi)//(2*pi))
    assert abs(x) < 4
    t = int(x*S)
    term = out = S
    for i in range(2, 101, 2):
        term = -term*t*t//(S*S*i*(i-1))
        out += term
    return Q(out, S)


def integer(v, sign=1):
    guard = Q(1, 10**38)
    y = (sign*v-guard)*SCALE//1
    assert y == (sign*v+guard)*SCALE//1
    return sign*y


def verify(detail):
    knots, profile = coefficients()
    check_norms(profile)
    pi, beta = constants()
    T, L = beta/FREQ, pi/FREQ
    assert Q("2.9999") < T < 3
    assert abs(1134903170*beta/pi-433494437) < Q(45, 100*1134903170)
    eps = Q(".35")/4000000
    total, lam = weight(knots)
    assert (pi-2*beta)/(8*FREQ)+eps < beta/2
    with (HERE/"tests.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    assert rows.pop(0) == ["centidegrees", "running_bound", "phase_bound", "margin", "guarantee"]
    assert len(rows) == 6
    for deg, row in zip((6500,6540,6541,6550,6600,7000), rows):
        a = pi*Q(deg, 36000)/FREQ
        assert 0 < a < T and T+a > 3 and T+a+Q("2.2") < L
        running = T+a-3+total+lam*(L-2*(T+a)+Q(".8"))
        cap = (T-a+running)/8
        diff = beta/2-cap-eps
        expected = [deg, integer(running, -1), integer(cap, -1), integer(diff), int(diff > 0)]
        assert list(map(int, row)) == expected
        if detail:
            print("upper", *expected)
    with (HERE/"controls.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    assert rows.pop(0) == ["centidegrees", "shift", "margin", "reject_true", "common_phase"]
    assert len(rows) == 8
    orders = list(range(1,24,2))
    terms = [x*cosine(pi/2-j*beta, pi) for j, x in zip(orders, profile)]
    assert terms[0]-sum(j*abs(x) for j, x in zip(orders[1:], terms[1:])) > Q(".5")
    for deg, row in zip((0,5500,6000,6300,6400,6424,6425,6500), rows):
        t = pi*deg/36000
        # Product to sum, integrating the two endpoints separately.
        shift = sum(x*(cosine(pi/2-j*(beta+t), pi)+cosine(pi/2-j*(beta-t), pi))/j
                    for j, x in zip(orders, profile))/(8*FREQ)
        diff = shift-beta/2-eps
        assert 0 < shift < Q(".75")
        expected = [deg, integer(shift), integer(diff), int(diff > 0), int(diff > 0)]
        assert list(map(int, row)) == expected
        if detail:
            print("example", *expected)
    print("506 verified both tables, 10 profile bounds and the dual certificate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
