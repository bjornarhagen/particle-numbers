"""New inputs. Ordinary products as probes, priced at prepared weight.
Nonnegative fixed-point recursion keeps rigorous lower bounds on probabilities.
"""
from math import isqrt, ceil
from fractions import Fraction as F
from functools import lru_cache
from blind_comparison import I, B, C, plus, mul
from unforced_weight import transitions
from one_view import weight
from fresh_splits import cases, fixed

UNIT=10**32


def canon(x):
    i,a,b,c=x
    return (i,a,max(b,c),min(b,c))


@lru_cache(None)
def floor_mass(x):
    w=weight(x)
    out=[0]*(w+1)
    out[-1]=4*UNIT
    total=4
    for y,r in transitions(x):
        k=int(2*r)
        assert k==2*r
        total+=k
        for j,v in enumerate(floor_mass(canon(y))):
            out[j]+=k*v
    return tuple(v//total for v in out)


def score(p,q):
    assert len(p)==len(q)
    a=b=0
    left=UNIT-sum(p)
    right=UNIT-sum(q)
    assert min(left,right)>=0
    for u,v in zip(p,q):
        a+=isqrt(u*v)
        b+=isqrt((u+left)*(v+right))+1
    assert a<=b
    assert b<UNIT
    assert ceil(F(461*UNIT,100*(UNIT-b)))==ceil(F(461*UNIT,100*(UNIT-a)))
    return ceil(F(461*UNIT,100*(UNIT-b))),F(UNIT-b,UNIT),F(UNIT-a,UNIT)


def prep(x,choice,ref):
    r=plus(I,ref)
    if choice=="left":
        return mul(r,x)
    return mul(plus(x,I) if choice=="shift" else x,r)


def law(x,choice):
    a,b=(floor_mass(canon(prep(x,choice,z))) for z in (B,C))
    return tuple((u+v)//2 for u,v in zip(a,b))


def bit(p):
    return sum(p[:-1]),p[-1]


if __name__=="__main__":
    trials=[z for w in (11,12) for z in cases(w)]
    for choice in ("right","shift","left"):
        costs=[]
        wins=[0,0,0]
        bitwins=0
        bitblind=0
        budget=0
        for x,y in trials:
            a,b=law(x,choice),law(y,choice)
            n,lo,hi=score(a,b)
            assert lo>0 and hi-lo<F(1,10**18)
            result=prep(x,choice,B)
            w=weight(result)
            assert w==3*(weight(x)+(choice=="shift"))
            assert sum(result)==sum(prep(y,choice,C))
            costs.append((n*w,n*sum(result)))
            control=fixed(x,y)
            for k,z in enumerate((control[0],control[1],min(control[:2]))):
                wins[k]+=n*w<z[0]
            budget+=n*sum(result)<min(v[1] for v in control[:2])
            u=x[0]-x[1]+(choice=="shift")
            if choice=="left" or u==-1:
                assert abs(a[-1]-b[-1])<10**6
                bitblind+=1
            else:
                bitwins+=score(bit(a),bit(b))[0]*w<min(control[:2])[0]
        print(choice,"beats raw, one pair and cheaper, bit wins",wins,bitwins,
              "bit blind, particle wins",bitblind,budget,"worst weight and particles",*map(max,zip(*costs)))
    print("states",floor_mass.cache_info().currsize)
