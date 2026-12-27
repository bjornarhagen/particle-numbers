"""Recompute the 247 placements with exact moment-curve formulas."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def table(name, fields):
    with (ROOT/(name+".csv")).open(newline="") as f:
        data = list(csv.DictReader(f))
        assert len(data)==len({tuple(r[k] for k in fields) for r in data})
        return {tuple(r[k] for k in fields):r for r in data}


def sqnorm(a):
    return 1+a*a+a**4


def length(a, b):
    # Plane intersections have projective coordinates (ab, -a-b, 1).
    return (a*b)**2+(a+b)**2+1


def down(x):
    unit = 1 << 80
    lo, hi = 0, 4*unit
    while hi-lo>1:
        mid = (lo+hi)//2
        if mid**2*x.denominator<=unit**2*x.numerator:
            lo = mid
        else:
            hi = mid
    return F(lo, unit)


def placement(row, ts, d, scale):
    k = 2*d+1
    pts = ts[:k]
    assert int(row["pairs"])==comb(k, 2) and int(row["triples"])==comb(k, 3)
    det = min((b-a)*(c-a)*(c-b) for a, b, c in combinations(pts, 3))
    assert det>0 and det*scale**3==F(row["determinant"])
    s = min((a-b)**2*length(a,b)/(sqnorm(a)*sqnorm(b)) for a,b in combinations(pts, 2))
    t = min((c-b)**2*sqnorm(a)/(length(a,b)*length(a,c))
            for a in pts for b,c in combinations(pts, 2) if a not in (b,c))
    assert s==F(row["sigma2"]) and t==F(row["delta2"])
    u, v = down(s), down(t)
    assert F(row["sigma"])==u>0 and F(row["delta"])==v>0
    C = k/v**d

    def global_bound(j):
        base = [factorial(i)**2*(2/u)**i for i in range(j+1)]
        return sum(base[-1]/a for a in base)

    b1, b2 = global_bound(d-1), global_bound(d)
    assert (b1,b2,C)==tuple(F(row[key]) for key in ("Bprev", "B", "C"))
    root = down(F(k))
    if root**2<k:
        root += F(1, 2**80)
    bound = root*(1+4*C)*(b1+b2)
    assert F(row["bound"])==bound
    for n, modes in [(k, range(-d, d+1))]+[(2*j, range(j-1, -j, -2)) for j in range(1, d+1)]:
        assert all((x-y)%n for x,y in combinations(modes, 2))
    return bound


def count(row, *values):
    for key, value in zip(("active", "nodal", "shared", "phase_count",
                           "hidden_samples", "extra_checks"), values, strict=True):
        assert row[key]==str(value), (key, value, row)


def products(row, ts, d):
    left, right = ts[:d], ts[d:2*d]
    extra = ts[2*d]
    aux = ts[2*d+1:-1]

    def value(roots, a, b):
        # Substitute (ab,-a-b,1) in each plane factor.
        return prod((r-a)*(r-b) for r in roots)

    nodes, visible, phases = set(), set(), {}
    for a in left+right:
        assert value(left, a, extra)!=value(right, a, extra)
        phases[a] = -1 if not value(left, a, extra) else 1
        for b in left+right+[extra]:
            if a==b:
                continue
            p, q = value(left, a, b), value(right, a, b)
            assert phases[a]*p==p and -phases[a]*q==q
            if b!=extra:
                (visible if p or q else nodes).add((a*b,-a-b))
    assert len(nodes)==d*d and len(visible)==d*(d-1)
    assert set(phases.values())=={-1, 1}
    for a in left+right+[extra]:
        assert len({(a*b,-a-b) for b in aux})==d
        assert all(not value(aux, a, b) for b in aux)
        assert value(aux, a, ts[-1])
    count(row, 2*d, len(nodes), len(visible), 2, 2*d*(2*d+1), 2*d+1)


def exceptions(witness):
    # On x=±y, y=±z and x=±z identify the two squared coordinates.
    # Coefficients of the two remaining squares determine both restrictions.
    phases = set()
    for first, other in ((0,1), (1,2), (0,2)):
        coefs = []
        for a,b in ((1,0), (0,1)):
            x,y,z = (a if j in (first,other) else b for j in range(3))
            coefs.append((x-y, y-z))
        p, q = next(v for v in coefs if any(v))
        r, t = F(p*p-q*q, p*p+q*q), F(2*p*q, p*p+q*q)
        assert all((a,b)==(r*a+t*b, t*a-r*b) for a,b in coefs)
        phases.add((r,t))
    assert phases=={(-1,0), (1,0), (0,-1)}
    # The first two plane pairs sharing x=±y intersect in the z axis,
    # which the remaining four planes avoid.
    nodes = {(1,y,z) for y,z in product((-1,1), repeat=2)}
    assert all(x*x==y*y==z*z for x,y,z in nodes)
    assert len(nodes)*comb(3, 2)==12
    count(witness.pop(("3","six")), 6, len(nodes), 3, len(phases), "", "")
    # Multiplying by the conjugate denominator gives the two coefficients
    # of (1+ij)^2, and the z coefficient of both linear forms is zero.
    meridians = set()
    for j in range(15):
        numer, imag, denom = 1-j*j, 2*j, 1+j*j
        assert numer+imag*j==denom and imag-numer*j==j*denom
        meridians.add((F(numer, denom), F(imag, denom)))
    assert len(meridians)==15
    count(witness.pop(("2","meridians")), 15, 1, 0, 15, "", "")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    geometry = table("placements", ("n","design"))
    witness = table("witnesses", ("n","design"))
    controls = table("controls", ("n",))
    missed = []
    for n in range(2, 9):
        d = n-1
        bounds = []
        for name in ("raw", "centered"):
            key = str(n), name
            ts = [F(j) if name=="raw" else F(j-d, d) for j in range(3*d+2)]
            bounds.append(placement(geometry.pop(key), ts, d, 1 if name=="raw" else d*d))
            products(witness.pop(key), ts, d)
        c = controls.pop((str(n),))
        ratio = bounds[0]/bounds[1]
        assert ratio==F(c["ratio"]) and int(c["smaller"])==(ratio>1)
        assert c["million"]==(str(int(ratio>10**6)) if n==8 else "")
        if ratio<=1 or (n==8 and ratio<=10**6):
            missed.append(n)
        if args.details:
            print(f"n={n} raw {float(bounds[0]):.7g}, centered {float(bounds[1]):.7g}, ratio {float(ratio):.7g}")
    exceptions(witness)
    assert not (geometry or witness or controls)
    print(f"247  Checked 14 placements and 16 ambiguity tests, missed bound comparisons {missed}")
