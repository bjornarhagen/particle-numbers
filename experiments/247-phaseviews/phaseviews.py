"""Exact placement bounds and ambiguity tests for separate circle phases."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod


UNIT = 2**80


def root(x, up=False):
    t = F(x)*UNIT**2
    r = isqrt(t.numerator//t.denominator)
    return F(r+int(up and r*r<t), UNIT)


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def line(u, v):
    w = cross(u, v)
    g = gcd(*w)
    assert g>0
    if next(a for a in w if a)<0:
        g = -g
    return tuple(a//g for a in w)


def sine2(u, v):
    return 1-F(dot(u, v)**2, dot(u, u)*dot(v, v))


def bounds(d, design, normals):
    pairs = list(combinations(normals, 2))
    triples = list(combinations(normals, 3))
    determ = min(abs(dot(u, cross(v, w))) for u, v, w in triples)
    assert determ>0
    s2 = min(sine2(u, v) for u, v in pairs)
    t2 = min(sine2(line(u, v), line(u, w))
             for u in normals for v, w in pairs if u not in (v, w))
    sigma, delta = root(s2), root(t2)
    assert min(sigma, delta)>0
    C = (2*d+1)/delta**d
    B = [F(1)]
    for j in range(1, d+1):
        B.append(1+2*j*j*B[-1]/sigma)
        assert len({m%(2*j) for m in range(1-j, j, 2)})==j
    k = 2*d+1
    assert len({m%k for m in range(-d, d+1)})==k
    bound = (B[d]+B[d-1])*(1+4*C)*root(k, up=True)
    return dict(n=d+1, design=design, pairs=len(pairs), triples=len(triples),
                determinant=determ, sigma2=s2, delta2=t2, sigma=sigma, delta=delta,
                C=C, Bprev=B[-2], B=B[-1], bound=bound)


def products(planes, x):
    return prod(dot(p, x) for p in planes)


def witness(d, design, normals):
    first, second = normals[:d], normals[d:2*d]
    last = normals[2*d]
    aux = normals[2*d+1:-1]
    zero, shared = set(), set()
    for a, b in combinations(first+second, 2):
        x = line(a, b)
        r, s = products(first, x), products(second, x)
        if (a in first)!=(b in first):
            assert r==s==0
            zero.add(x)
        else:
            assert (r==0)!=(s==0)
            shared.add(x)
    assert len(zero)==d*d and len(shared)==d*(d-1)
    phases = set()
    for a in first+second:
        x = line(a, last)
        r, s = products(first, x), products(second, x)
        sign = -1 if a in first else 1
        assert (r, s)==(sign*r, -sign*s) and (r or s)
        phases.add(sign)
    assert len(phases)==2
    # Complete-plane equality on each of the original views follows from
    # the factor with that normal. The extra intersections certify activity.
    sample_count = 0
    for a in normals[:2*d+1]:
        directions = {line(a, b) for b in aux}
        assert len(directions)==d
        assert all(products(aux, v)==0 for v in directions)
        assert products(aux, line(a, normals[-1]))!=0
        sample_count += 2*len(directions)
    return dict(n=d+1, design=design, active=2*d, nodal=len(zero), shared=len(shared),
                phase_count=len(phases), hidden_samples=sample_count, extra_checks=2*d+1)


def degeneracies():
    # Check the restricted quadratics on three lines spanning all
    # binary quadratic evaluations, using the indicated plane bases.
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    planes = []
    for i, j, k, phase in ((0, 1, 2, (-1, 0)), (1, 2, 0, (1, 0)), (0, 2, 1, (0, -1))):
        for sign in (1, -1):
            a = tuple(x+sign*y for x, y in zip(axes[i], axes[j]))
            b = axes[k]
            planes.append((line(a, b), phase))
            active = False
            for x, y, z in (a, b, tuple(x+y for x, y in zip(a, b))):
                p, q = x*x-y*y, y*y-z*z
                r, t = phase
                assert (r*p+t*q, t*p-r*q)==(p, q)
                active |= bool(p or q)
            assert active
    assert any(dot(a, cross(b, c)) for a, b, c in combinations([v for v, _ in planes], 3))
    nodes = [line(a, b) for (a, s), (b, t) in combinations(planes, 2) if s!=t]
    assert all(x*x==y*y==z*z for x, y, z in nodes)
    assert len(nodes)==12 and len(set(nodes))==4
    # The restriction on a meridian is linear. Both polar values vanish.
    phases = set()
    for j in range(15):
        p = F(1-j*j, 1+j*j)
        q = F(2*j, 1+j*j)
        assert p*p+q*q==1
        for x, y, z in ((1, j, 0), (0, 0, 1), (0, 0, -1)):
            assert (p*x+q*y, q*x-p*y)==(x, y)
        phases.add((p, q))
    assert len(phases)==15
    return [dict(n=3, design="six", active=6, nodal=len(set(nodes)), shared=3,
                 phase_count=3, hidden_samples="", extra_checks=""),
            dict(n=2, design="meridians", active=15, nodal=1, shared=0,
                 phase_count=len(phases), hidden_samples="", extra_checks="")]


def save(name, rows):
    with open(name+".csv", "w", newline="") as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    places, tests, controls = [], [], []
    for d in range(1, 8):
        for design in ("raw", "centered"):
            if design=="raw":
                normals = [(1, j, j*j) for j in range(3*d+2)]
            else:
                normals = [(d*d, d*j, j*j) for j in range(-d, 2*d+2)]
            places.append(bounds(d, design, normals[:2*d+1]))
            tests.append(witness(d, design, normals))
        ratio = places[-2]["bound"]/places[-1]["bound"]
        controls.append(dict(n=d+1, ratio=ratio, smaller=int(ratio>1),
                             million=int(ratio>10**6) if d==7 else ""))
    save("placements", places)
    save("witnesses", tests+degeneracies())
    save("controls", controls)
