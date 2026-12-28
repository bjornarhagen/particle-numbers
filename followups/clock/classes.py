"""Certify small-class sizes from the single brightness polynomial PP*.
NumPy proposes centers only. Every pass/fail test on them is integral.
"""
from itertools import combinations
from math import comb
from pathlib import Path
import runpy,json
import numpy as np

old=runpy.run_path(str(Path(__file__).with_name("exact.py")))
D=10**11
R=5000

def norm(z):
    x,y=z
    return x*x+y*y

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def times(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]

def conj(a):
    return a[0],-a[1]

def l1(z):
    return abs(z[0])+abs(z[1])

def contains_root(coeff,z):
    # In D^n P((z+R*y)/D), linear dominance on |y|=1 gives one root.
    n=len(coeff)-1
    t=[(0,0) for _ in coeff]
    for j,a in enumerate(coeff):
        b=a
        for m in range(j,-1,-1):
            t[m]=add(t[m],times(b,(comb(j,m)*D**(n-j)*R**m,0)))
            b=times(b,z)
    return max(map(abs,t[1]))>l1(t[0])+sum(map(l1,t[2:]))

def bounds(z,r):
    x,y=map(abs,z)
    return max(x-r,0)**2+max(y-r,0)**2,(x+r)**2+(y+r)**2

def case(K):
    # The coefficients of z^(2K)|f|^2 are independently recomputed exact lags.
    f=old['source'](K,1,1)
    power,lag=old['observe'](f,K,1)
    approx=np.roots([complex(x,y) for x,y in lag[::-1]])
    centers=[(round(D*float(v.real)),round(D*float(v.imag))) for v in approx]
    assert len(centers)==4*K and all(contains_root(lag,c) for c in centers)
    for a,b in combinations(centers,2):
        assert norm(add(a,(-b[0],-b[1])))>4*R**2
    inside=[c for c in centers if bounds(c,R)[1]<D**2]
    outside=[c for c in centers if bounds(c,R)[0]>D**2]
    assert len(inside)==len(outside)==2*K
    pairs=[]
    for a in inside:
        # A real partner satisfies alpha * conj(beta) = 1.
        possible=[]
        for b in outside:
            test=add(times(a,conj(b)),(-D*D,0))
            if max(map(abs,test))<=R*(l1(a)+l1(b)+R):
                possible.append(b)
        assert len(possible)==1
        pairs.append((a,possible[0]))
    assert len(set(b for a,b in pairs))==2*K
    total=passed_product=passed_both=0
    for subset in combinations(range(2*K),K):
        total+=1
        low=high=power[-1]
        sm=(0,0)
        for i,(a,b) in enumerate(pairs):
            z=a if i in subset else b
            L,H=bounds(z,R)
            low*=L
            high*=H
            sm=add(sm,z)
        if not low<=power[0]*D**(4*K)<=high: continue
        passed_product+=1
        L,H=bounds(sm,2*K*R)
        if L*power[-1]<=power[-2]*D**2<=H*power[-1]:
            passed_both+=1
    # Remove the common phase by fixing the nonzero leading coefficient.
    witnesses=set()
    for s in (1,-1):
        for h in ((1,-1) if K>2 else (0,)):
            p=old['source'](K,s,h)
            assert old['observe'](p,K,1)==(power,lag)
            assert old['winding'](p,1)==0
            witnesses.add(tuple(times(p.get(j,(0,0)),conj(p[K])) for j in range(-K,K+1)))
    assert len(witnesses)==passed_both
    return dict(K=K,certified_disks=4*K,zero_winding_choices=total,product_survivors=passed_product,
                product_and_sum_survivors=passed_both,distinct_witnesses=len(witnesses))

def run():
    return [case(k) for k in (2,3,5)]

if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
