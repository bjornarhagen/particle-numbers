"""Exact survival at an independent exponential time. Quotient by symmetries."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from functools import lru_cache
from ring_affinity import necessary

D=(-1,1)
A=list(product(range(3),D))


@lru_cache(None)
def key(s):
    return min(tuple(sorted(((r*x+t)%3,r*v) for x,v in s))
               for r,t in product(D,range(3)))


def solve(M):
    for j in range(len(M)):
        assert M[j][j]
        M[j]=[x/M[j][j] for x in M[j]]
        for i,row in enumerate(M):
            if i!=j and row[j]:
                M[i]=[x-row[j]*y for x,y in zip(row,M[j])]
    return [r[-1] for r in M]


def survival(keep,rho=1,q=F(1,2),alpha=1):
    states=sorted({key(s) for m in (3,4) for s in combinations_with_replacement(A,m)})
    idx={s:i for i,s in enumerate(states)}
    M=[[F(0)]*(len(states)+1) for s in states]
    for s,i in idx.items():
        row=M[i]
        row[-1]=row[i]=F(q)
        for j,(x,v) in enumerate(s):
            z=s[:j]+s[j+1:]
            row[i]+=alpha+F(rho,2)
            row[idx[key(z+(((x+v)%3,v),))]]-=alpha
            row[idx[key(z+((x,-v),))]]-=F(rho,2)
            for h,(y,w) in enumerate(s[:j]):
                if x!=y:
                    continue
                row[i]+=1
                if len(s)==3:
                    rest=z[:h]+z[h+1:]
                    for b in product((v,w) if keep else D,D,D):
                        out=rest+tuple((x,u) for u in b)
                        row[idx[key(out)]]-=F(1,24)
    ans=solve(M)
    assert len(states)==34
    return sum(ans[idx[key(s)]] for s in product(A,repeat=3))/216


if __name__=="__main__":
    for rho in (0,1,10):
        p,r=survival(False,rho),survival(True,rho)
        assert 0<r<p<1
        print("refresh, IBB, IBC, difference, necessary",rho,float(p),float(r),
              float(p-r),necessary((p,1-p),(r,1-r)))
    assert survival(False,alpha=0)==survival(True,alpha=0)
