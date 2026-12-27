"""Study 267. Check the probabilities by differentiating rotations."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path


def read(name):
    with (Path(__file__).resolve().parent/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def sign(x):
    return (x>0)-(x<0)


def rowdot(a,b):
    return sum(j*k for j,k in zip(a,b))


def inner(A,B):
    return sum(rowdot(a,b) for a,b in zip(A,B))


def powers(n,chi):
    # For a symmetric coefficient matrix, angular momentum acts by
    # -i times the commutator with the infinitesimal rotation matrix.
    x,y,z = n
    N = rowdot(n,n)
    K = ((0,-z,y),(z,0,-x),(-y,x,0))
    def op(M):
        return [[-rowdot(row,v)-rowdot(u,col) for col,v in zip(M,K)]
                for row,u in zip(M,K)]
    A = ((2,0,0),(0,-1,0),(0,0,-1))
    B = ((0,0,0),(0,chi,0),(0,0,-chi))
    R,S = A,B
    values = []
    for k in range(1,5):
        R,S = op(R),op(S)
        a = inner(A,R)+3*inner(B,S)
        b = inner(A,S)-inner(B,R)
        if k%2:
            assert not a
            num = 3*b
        else:
            assert not b
            num = a
        values.append(F((-1)**(k//2)*num,12*N**(k//2)))
    return values


def decisions(p0,d2,N,w):
    allowed = 0
    for j in (-1,1):
        e = 1000-8*(1000*p0+j)
        if abs(e)<=248:
            continue
        for gap in (-2,0,0,2):
            if e<0:
                assert w==0
            elif (1000*d2)**2<=3*N*(22-gap*sign(d2))**2:
                continue
            else:
                assert w==2*sign(d2)
            allowed += 1
    return allowed


def verify(row,n,k):
    N = rowdot(n,n)
    m1,m2,m3,m4 = powers(n,k)
    d2 = (m3-m1)/6
    d1 = m1-2*d2
    s2 = (m4-m2)/12
    s1 = m2-4*s2
    p0 = 1-s1-s2
    assert tuple(F(row[j]) for j in ("p0","d1","s1","d2","s2"))==(p0,d1,s1,d2,s2)
    assert m1==0 and m2==2 and m4==6+4*p0
    a,b,c = (F(x*x,N) for x in n)
    q = a,b,c
    assert 4*p0==3*rowdot(q,q)-1
    assert d2*N==-3*k*n[0]*n[1]*n[2]
    h = (1+4*p0)/3
    for t in q:
        assert t**3-t*t+t*(1-h)/2==d2*d2/(9*N)
    assert (1-h)/2==a*b+b*c+c*a and d2*d2==9*N*a*b*c
    r = 2*p0
    assert 27*a*b*c==1-3*r+2*sum((3*t-1)**3 for t in q)/6

    i,j,l = sorted(abs(x) for x in n)
    if i+j<l:
        w,zeros = 0,0
        assert 8*p0>1
    elif i+j==l:
        w,zeros = None,2 if i else 4
        assert 8*p0==1
    else:
        w,zeros = -2*k*sign(n[0]*n[1]*n[2]),0
        assert 8*p0<1 and sign(w)==sign(d2)
    assert row["w"]==("" if w is None else str(w)) and int(row["nodes"])==zeros
    assert 6*d2*d2<=N or w in (2,-2)
    assert int(row["accepted"])==decisions(p0,d2,N,w)


def challenge(orbits,tests):
    def check(key,a,b,c,ok):
        t = tests.pop(key)
        assert tuple(F(t[r]) for r in "abc")== (a,b,c)
        assert int(t["passes"])==int(ok)
    for x,y in ((1,1),(3,1),(2047,1024),(2049,1024)):
        a,b = (int(orbits[(x,y,y,j)]["accepted"]) for j in (1,-1))
        target = 0 if x>4 else 8
        check(f"errors_{x}",a,b,target,a==b==target)
    a,b = (orbits[(1,1,1,j)] for j in (1,-1))
    x,y = int(a["w"]),int(b["w"])
    check("conjugation",x,y,0,x==-2 and y==2 and a["p0"]==b["p0"]=="0")
    def low(s):
        a,b,c = (F(u,42) for u in s)
        return 3*a*b*c,(a-c)**2/2
    a,b = low((5,5,32))
    x,y = low((20,20,2))
    check("low_moments",a,b,y,a==x and (8*b-1)*(8*y-1)<0)

    for i,num in enumerate((6,16,-16,256,-256)):
        t = F(1,num)
        z = F(81,100) if i==0 else 3*(F(1,4)+t/8)
        # Dot products of the three complex diagonal coefficients follow
        # from their zero sum. Here q=(1+sqrt(z),1,1-sqrt(z))/3.
        l,m = 1-t/2,1+t
        assert 2*l+m==3
        central = z*(4*l-m)/18
        area2 = l*m-(m/2)**2
        assert 0<z<1 and area2>0
        # Positive orientation gives D negative in the positive octant.
        abc = (1-z)/27
        signed_square = 4*area2*abc
        assert 0<signed_square<F(1,18)
        assert central==(1-t)*z/6
        h = (1+4*central)/3
        u,v = (1-h)/2,signed_square/3
        def poly(x):
            return x*x*(x-1)+u*x-v
        # Discriminant after centering at 1/3.
        disc = -4*(u-F(1,3))**3-27*poly(F(1,3))**2
        ok = disc>0 and u>0 and v>0 and sign(3-4*z)==sign(8*central-1)
        if not i:
            assert central==F(9,80) and signed_square==F(133,6480)
            ok &= poly(0)<0<poly(F(1,10)) and poly(F(1,2))<0<poly(1)
        check(f"false{i}",t,central,signed_square,ok)
    for i in (0,1,-1):
        r = F(1,2)+F(i,256)
        p = (1-r)/3
        d = 3*p*p*(1-2*p)
        check(f"edge{i}",r,r*r/2,d,sign(1-18*d)==i)


def main(details):
    source = read("orbits")
    rows = {tuple(int(r[k]) for k in ("x","y","z","chi")):r for r in source}
    axes = {v for v in product(range(-4,5),repeat=3) if gcd(*v)==1}
    axes.update([(2047,1024,1024),(2049,1024,1024)])
    assert len(source)==len(rows)==2*len(axes)
    for n,k in product(axes,(1,-1)):
        verify(rows[(*n,k)],n,k)
    controls = read("controls")
    tests = {r["test"]:r for r in controls}
    assert len(tests)==len(controls)
    challenge(rows,tests)
    assert not tests
    if details:
        answers = sum(int(r["accepted"]) for r in source)
        print(f"267 checked {len(source)} orientations and {len(controls)} controls")
        print(f"      decisions {answers}, abstentions {8*len(source)-answers}")
        print("      misses",[r["test"] for r in controls if r["passes"]!="1"])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
