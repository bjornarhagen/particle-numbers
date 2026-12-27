"""Independently check the integer and geometric tests of study 141."""
from collections import defaultdict
import csv
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def rows(name,fields):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==fields.split()
        return list(data)


def legendre(ell,m,z):
    # Rodrigues' formula, omitting a common positive denominator.
    derivative = ell+abs(m)
    total = 0
    for i in range((derivative+1)//2,ell+1):
        coefficient = comb(ell,i)*(-1)**(ell-i)
        total += coefficient*factorial(2*i)//factorial(2*i-derivative)*z**(2*i-derivative)
    return (total>0)-(total<0)


def verify_modes():
    data = rows("modes","ell m sphere ring sign0 sign_half w0 w_half sparse")
    expected = [(l,m) for l in range(8) for m in range(-l,l+1)]
    hidden,misses = [],[]
    for row,(ell,m) in zip(data,expected,strict=True):
        a,b = legendre(ell,m,0),legendre(ell,m,Fraction(1,2))
        if not a:
            hidden.append((ell,m))
        if not b:
            misses.append((ell,m))
        assert bool(a)==((ell+m)%2==0)
        # Neighboring phases change by at most 2*|m|/16 < pi, so the
        # polygon uses the principal argument on each arc and winds m.
        coarse = (m+4)%8-4 if m==7 else ""
        line = (ell,m,ell*(ell+1),m*m,a,b,m if a else "undefined",
                m if b else "undefined",coarse)
        assert row==list(map(str,line))
    return len(data),len(hidden),misses


def add(vector,basis):
    work = [Fraction(v) for v in vector]
    for i,row in basis.items():
        if work[i]:
            work = [x-work[i]*y for x,y in zip(work,row,strict=True)]
    pivot = next((i for i,v in enumerate(work) if v),None)
    if pivot is not None:
        basis[pivot] = [v/work[pivot] for v in work]


def verify_shells():
    data = rows("shells","n planes k rank gain missing node2")
    stream = iter(data)
    # For R_nl = exp(-r/2)*(a+br), the radial equation at E=-1/8
    # multiplied by r² exp(r/2) has these constant and linear terms.
    for ell,a,b in ((0,2,-1),(1,0,1)):
        assert -ell*(ell+1)*a==0 and a+2*b-ell*(ell+1)*b==0
        assert (a+2*b==0)==(ell==0)
    for n in range(1,9):
        for style in ("general","axis","repeat"):
            basis = defaultdict(dict)
            last = 0
            for k in range(1,n+2):
                j = 0 if style=="repeat" else k-1
                h = j**2 if style=="general" else 0
                for d in range(n-2,n):
                    # Evaluate the homogeneous parts separately at d+1
                    # points on the plane. This interpolates a degree d
                    # polynomial in y with z fixed at one.
                    for y in range(d+1):
                        x = -j*y-h
                        vector = [x**(d-u-v)*y**u for u in range(d+1) for v in range(d-u+1)]
                        add(vector,basis[d])
                current = sum(len(b) for b in basis.values())
                assert current==n*n-max(0,n-(1 if style=="repeat" else k))**2
                node = len(basis[1]) if n==2 else ""
                if n==2:
                    assert node==(2 if k==1 or style=="repeat" else 3)
                line = (n,style,k,current,current-last,n*n-current,node)
                assert next(stream)==list(map(str,line))
                last = current
    assert next(stream,None) is None
    return len(data)


def verify(details):
    modes,hidden,misses = verify_modes()
    ranks = verify_shells()
    if details:
        print("Hidden on equator",hidden,"at z=1/2",misses)
    print(f"141  Verified {modes} modes, {ranks} ranks")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify("--details" in sys.argv)
