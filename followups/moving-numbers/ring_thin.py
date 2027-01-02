"""Decode from one fixed clock using only initial weights zero and four after thinning."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from functools import lru_cache
from math import comb
from ring_walk import solve
from ring_stop import law


def canonical(s):
    return min(tuple(sorted((b*(x-y))%5 for x in s)) for y in s for b in (1,-1))


@lru_cache(None)
def lights(size,drops):
    if drops==0:
        return {canonical(x):F(1) for x in combinations_with_replacement(range(5),size)}
    prev=lights(size-1,drops-1)
    states=sorted({canonical(x) for x in combinations_with_replacement(range(5),size)})
    index={s:j for j,s in enumerate(states)}
    rows=[]
    rhs=[]
    for j,s in enumerate(states):
        row={j:F(1,5)+size}
        z=0
        for h,x in enumerate(s):
            rest=s[:h]+s[h+1:]
            for d in (-1,1):
                m=index[canonical(rest+(x+d,))]
                row[m]=row.get(m,0)-F(1,2)
            count=s[:h].count(x)
            row[j]+=count
            z+=count*prev[canonical(rest)]
        rows.append(row)
        rhs.append(z)
    return dict(zip(states,solve(rows,rhs)))


@lru_cache(None)
def feature(w):
    if w=="LLLL":
        u,v=[sum(lights(4,r)[canonical(x)] for x in product(range(5),repeat=4))/625
             for r in (1,2)]
        return 1-u,v
    x,_,z=law(5,F(1,5),w)
    return x,z


def measure(x):
    i,a,b,c=x
    w=i+a+2*(b+c)
    p=F(1,w)
    out=[0,0]
    for y in product(*[range(min(4,t)+1) for t in x]):
        l,h=y[0]+y[1],y[2]+y[3]
        if l+2*h!=4:
            continue
        tag="LLLL" if l==4 else ("BC" if y[2]==y[3] else "BB") if l==0 else ("IIB","IAB","AAB")[y[1]]
        mass=p**sum(y)*(1-p)**(sum(x)-sum(y))
        for t,s in zip(x,y):
            mass*=comb(t,s)
        for j,z in enumerate(feature(tag)):
            out[j]+=mass*z
    return w,(1-p)**sum(x),*out


def inverse(w,empty,s,t):
    p=F(1,w)
    N=next(z for z in range(w+1) if (1-p)**z==empty)
    H,L=w-N,2*N-w
    def f(r):
        return p**r*(1-p)**(N-r)
    base=[comb(H,2)*f(2)*feature("BB")[j]+H*comb(L,2)*f(3)*feature("IIB")[j]
          +comb(L,4)*f(4)*feature("LLLL")[j] for j in (0,1)]
    bc=(s-base[0])/(f(2)*(feature("BC")[0]-feature("BB")[0]))
    t-=base[1]+bc*f(2)*(feature("BC")[1]-feature("BB")[1])
    a=t/(H*(L-1)*f(3)*(feature("IAB")[1]-feature("IIB")[1])) if L>=2 else 0
    return L,H,a,bc


if __name__=="__main__":
    for tag in ("LLLL","BB","BC","IIB","IAB","AAB"):
        print(tag,*[round(float(v),9) for v in feature(tag)])
    for i,a,b,c in product(range(5),repeat=4):
        x=i+1,a,b+1,c+1
        assert inverse(*measure(x))==(i+a+1,b+c+2,a,(b+1)*(c+1))
    print("finite clock inversions",5**4)
