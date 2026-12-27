"""271. Exact signed decisions and Gaussian comparisons near a common node."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from math import lcm, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 1<<80
ANGLES = [(F(1),F(0)), (F(-1,2),F(-1,2)), (F(-1,2),F(1,2))]


def fields(label,e,axes,c,d):
    # Each entry is a+b sqrt(q). Here sin(2φ)=d sqrt(3).
    H = F(1,5 if axes == 4 else 3)
    r = 1-H
    s2 = 3*d*d
    l = (1+H)/2
    factor = 1/(1+(1 if label==2 else 3)*e**2)
    assert c*c+s2 == 1
    a2 = l*l*c*c+H*s2
    a1 = r*(H*c*c+s2)
    a0 = F(3,4)*r*r*c*c
    if label == 2:
        a2 += e**2*(l*l*s2+H*c*c)
        a1 += e**2*r*(H*s2+c*c)
        a0 += e**2*F(3,4)*r*r*s2
        b2,b1 = 2*e*l*H, 2*e*r*H
        q = int(1/H)
    else:
        a2 += e**2*F(9,4)*r*r
        a1 += e**2*9*r*H
        a0 += e**2*F(3,4)*(1-3*H)**2
        b2 = -3*e*r*d*(H if axes==4 else 1)
        b1 = -2*b2
        q = 15 if axes == 4 else 1
    assert (a0+a1+a2)*factor == 1
    dist = {0:(factor*a0,F(0))}
    for index,total,diff in [(1,a1,b1),(2,a2,b2)]:
        assert total >= 0 and total*total >= q*diff*diff
        for sign in (1,-1):
            a,b = factor*total/2, factor*sign*diff/2
            dist[sign*index] = (a,b) if q>1 else (a+b,F(0))

    law = defaultdict(lambda:(F(0),F(0)))
    for m,(a,b) in dist.items():
        k = m//2 if abs(m)==2 else (-2*m if axes==4 else 0)
        x,y = law[k]
        law[k] = x+a,y+b
    unit = F(3 if axes==4 else 15,4)
    mean = unit*factor*(b2 if axes==7 else b2-2*b1)
    if label==0:
        coef = 3*H if axes==7 else H
        assert mean == -F(3,2)*r*coef*(F(15,2)*factor*e)*d
    return law, q, mean


def pole(label,e):
    a,b = (e,F(0)) if label==2 else (F(0),e)
    den = 2*(1+a*a+3*b*b)
    out = {-1:((1-a)**2/den,F(0)),0:(6*b*b/den,F(0)),1:((1+a)**2/den,F(0))}
    assert sum(x for x,y in out.values())==1
    assert F(15,4)*(out[1][0]-out[-1][0]) == 15*a/den
    return out


def power(law,q,n):
    den = lcm(*(x.denominator for pair in law.values() for x in pair))
    items = [(k,int(x*den),int(y*den)) for k,(x,y) in law.items() if x or y]
    p = {0:(1,0)}
    for _ in range(n):
        nxt = defaultdict(lambda:(0,0))
        for m,(a,b) in p.items():
            for k,x,y in items:
                u,v = nxt[m+k]
                nxt[m+k] = (u+a*x+q*b*y,v+a*y+b*x)
        p = nxt
    assert tuple(map(sum,zip(*p.values()))) == (den**n,0)
    return den**n,p

def decisions(label,e,axes,N):
    unit = F(3 if axes==4 else 15,4)
    H = F(1,5 if axes==4 else 3)
    compare = 4*unit**2/(F(15,4)**2*F(9,4)*H*(1-H)**2)
    assert compare == (F(5,9) if axes==4 else 12)
    total, P = power(pole(label,e),1,N//2)
    groups, means = [],[]
    for c,d in ANGLES:
        weights,q,avg = fields(label,e,axes,c,d)
        den,counts = power(weights,q,N//6)
        total *= den
        groups.append(counts)
        means.append(avg)
    if label==2:
        assert len(set(means)) == 1
    T = defaultdict(lambda:(0,0))
    for j,(a,b) in groups[0].items():
        for k,(u,v) in groups[1].items():
            x,y = a*u+q*b*v, a*v+b*u
            for l,(z,w) in groups[2].items():
                t = j*j+k*k+l*l-j*k-k*l-j*l
                r,i = T[t]
                T[t] = r+x*z+q*y*w,i+x*w+y*z
    assert all(a>=0 and b==0 for a,b in T.values())

    result = [0]*4  # minus, zero, plus, tie
    for p,(a,b) in P.items():
        assert b==0
        for t,(x,y) in T.items():
            diff = p*p*compare.denominator-t*compare.numerator
            j = 3 if diff==0 else 1 if diff<0 else 2 if p>0 else 0
            result[j] += a*x
    assert sum(result)==total
    return [F(t,total) for t in result]


def sqrt_range(x):
    t = isqrt((x*UNIT**2)//1)
    return F(t,UNIT), F(t+(t*t<x*UNIT**2),UNIT)

def main():
    rows,checks = {},{}
    def note(tag,v,w=None):
        assert tag not in rows
        rows[tag] = (v,v if w is None else w)
    def test(tag,v):
        checks[tag] = v,int(v>0)

    sigma = F(225,8)
    limits, shift = {}, {}
    for axes in (4,7):
        base = f"d{axes}_"
        H = F(1,5 if axes==4 else 3)
        score = F(3 if axes==4 else 15,4)
        g2 = F(9,4)*H*(1-H)**2
        B = C = off = F(0)
        for c,d in ANGLES:
            law,q,mean = fields(2,F(0),axes,c,d)
            assert mean == 0 and all(y==0 for x,y in law.values())
            var = score**2*sum(k*k*x for k,(x,y) in law.items())
            B += 8*var*c*c/(3*g2)
            C += 8*var*d*d/g2
            off += var*c*d
        assert off == 0
        assert (B,C)==((F(25,2),F(175,8)) if axes==4 else (F(1125,16),F(975,16)))
        note(base+"B",B)
        note(base+"C",C)
        lo = 1-sqrt_range(max(B,C)/(max(B,C)+sigma))[1]
        hi = 1-sqrt_range(min(B,C)/(min(B,C)+sigma))[0]
        limits[axes] = lo,hi
        note(base+"turn",lo,hi)
        shift[axes] = sqrt_range(F(15,256)**2/C)[1]
        note(base+"shift",shift[axes])
    change = sqrt_range(F(15,256)**2/sigma)[1]
    difference = limits[4][0]-limits[7][1]
    note("center_gap",difference)
    note("pole_shift",change)
    test("limit_plus",difference/2-2*change-F(1,20))
    test("limit_zero",difference-sum(shift.values())-F(3,25))

    tie = F(0)
    reversals = []
    for label in [0,2]:
        for den in [64,4]:
            e = F(1,den)
            prefix = f"f{label}_e{den}_"
            magnitude = F(15,2)*e/(1+e*e*(3 if label==0 else 1))
            note(prefix+"margin",magnitude)
            test(prefix+"strict",magnitude)
            for N in (12,24,48,96):
                tag = prefix+str(N)
                vals = {}
                for axes in (4,7):
                    probs = decisions(label,e,axes,N)
                    for k,v in zip(("minus","zero","plus","tie"),probs):
                        note(f"{tag}_d{axes}_{k}",v)
                    tie = max(tie,probs[-1])
                    vals[axes] = probs
                better,worse = (4,7) if label==2 else (7,4)
                j = 2 if label==2 else 1
                gap = vals[better][j]-vals[worse][j]
                note(tag+"_gap",gap)
                if den==64:
                    test(tag+"_lead",gap)
                    note(tag+"_ties_to_rival",gap-vals[worse][-1])
                elif label==0:
                    reversals.append(-gap)
    test("tie",tie)
    test("reversal",max(reversals))
    for name,table,header in (("bounds",rows,"name lower upper"),("controls",checks,"name margin passed")):
        with (ROOT/(name+".csv")).open("w",newline="") as file:
            writer = csv.writer(file,lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows((k,*v) for k,v in table.items())
    print("271 misses",[k for k,v in checks.items() if not v[1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
