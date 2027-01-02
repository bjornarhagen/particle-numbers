"""Retain particle roles until the first collision. Never assume the pair is uniform."""
from itertools import product
from fractions import Fraction as F
from ring_headings import reaction
from ring_finite_memory import survival,solve,key,A


def full(kinds):
    def reduce(s):
        if len(s)==4:
            return key(s)
        x,v=s[0]
        return tuple(((y-x)*v%3,w*v) for y,w in s)
    states=sorted({reduce(s) for m in (3,4) for s in product(A,repeat=m)})
    idx={s:i for i,s in enumerate(states)}
    mat=[[F(0)]*(1+len(states)) for s in states]
    for s,i in idx.items():
        row=mat[i]
        row[-1]=row[i]=F(1,2)
        for j,(x,v) in enumerate(s):
            row[i]+=F(3,2)
            for dest,r in ((((x+v)%3,v),1),((x,-v),F(1,2))):
                t=s[:j]+(dest,)+s[j+1:]
                row[idx[reduce(t)]]-=r
            for k,(y,w) in enumerate(s[:j]):
                if x!=y:
                    continue
                row[i]+=1
                if len(s)==3 and min(kinds[k],kinds[j])>=2:
                    for z,r in reaction(kinds[k],w,kinds[j],v,1):
                        choices=[(h,) if h else (-1,1) for a,h in z]
                        for signs in product(*choices):
                            t=(s[0],)+tuple((x,h) for h in signs)
                            row[idx[reduce(t)]]-=F(r,4*2**sum(h==0 for a,h in z))
    ans=solve(mat)
    return sum(ans[idx[reduce(s)]] for s in product(A,repeat=3))/216


for k in (2,3):
    actual=full((0,2,k))
    assert actual==survival(k==3)
    print("labelled calculation",k,float(actual))
