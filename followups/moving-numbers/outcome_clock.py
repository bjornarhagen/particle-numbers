"""Assign one clock to each distinct product multiset of the presented pair."""
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from functools import lru_cache
from blind_comparison import BINARY
from one_view import weight


def contacts(x,extra=1,time=1,split=None):
    for j,k in combinations_with_replacement(range(4),2):
        count=x[j]*(x[k]-(j==k))//(1+(j==k))
        if not count:
            continue
        choices={BINARY[j][k],BINARY[k][j]}
        t=split if split is not None and j>=2 else extra
        rate=F(time*count)*(1+(len(choices)-1)*t)/len(choices)
        assert rate>0
        for z in sorted(choices):
            y=tuple(x[q]-(q==j)-(q==k)+z[q] for q in range(4))
            yield y,rate


@lru_cache(None)
def jet(x,k,extra=1,time=1,split=None):
    if k==0:
        return F(1)
    past=jet(x,k-1,extra,time,split)
    result=F(0)
    for y,rate in contacts(x,extra,time,split):
        result-=rate*past
        if weight(x)==weight(y):
            result+=rate*jet(y,k-1,extra,time,split)
    return result


def signal(x,extra=1,time=1,split=None):
    return tuple(jet(x,j,extra,time,split) for j in (1,2,3))


def tail_decode(w,d,curvature,total):
    from math import isqrt
    r=total-d
    assert r>0
    g=(d*d-curvature)/r
    k=w*(w-1)//2-d
    disc=(g+1)**2-4*k
    assert int(disc)==disc and isqrt(int(disc))**2==disc
    h=(int(g)+1-isqrt(int(disc)))//2
    i=int(g)+2-3*h
    a=w-i-2*h
    bc=r-h*(h-1)//2
    delta=isqrt(int(h*h-4*bc))
    return i,a,(h+delta)//2,(h-delta)//2


if __name__=="__main__":
    changed=[(j,k) for j,k in combinations_with_replacement(range(4),2) if BINARY[j][k]!=BINARY[k][j]]
    print("noncommuting index pairs",changed)
    count=0
    for x in product(range(6),repeat=4):
        i,a,b,c=x
        if b+c<2:
            continue
        w=weight(x)
        d,curvature,_=signal(x)
        total=sum(r for _,r in contacts(x))
        for y,_ in contacts(x):
            if weight(y)==w:
                assert sum(r for _,r in contacts(y))>total
        assert tail_decode(w,-d,curvature,total)==(i,a,max(b,c),min(b,c))
        count+=1
    print("tail checks",count)
