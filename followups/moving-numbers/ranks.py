"""Exact candidate for two incoming trains on an undisturbed chain."""
from collections import Counter
from heapq import merge
from itertools import product
from random import Random

from bounded import edge_kick


def ranks(right,left):
    """Right movers from right to left. Left movers from left to right."""
    r=list(reversed(right))
    l=list(left)
    y=r+l
    assert all(a<b for a,b in zip(y,y[1:]))
    colors=[x%2 for x in r]+[1-x%2 for x in l]
    offset=[0] if y else []
    for a,b in zip(colors,colors[1:]):
        offset.append(offset[-1]+(a!=b))
    free=[x+h for x,h in zip(y,offset)]
    return free[:len(r)],free[len(r):],offset


def snapshot(model,t):
    r,l,offset=model
    ordered=merge((x+t for x in r),(x-t for x in l))
    return Counter(x-h for x,h in zip(ordered,offset))


def dense(state,lo,hi):
    return [state[i] for i in range(lo,hi+1)]


def compatible(u):
    return (max(u,default=0)<=2 and
            all(a*b==0 or a==b for a,b in zip(u,u[1:])))


def check(right,left,h=45):
    model=ranks(right,left)
    last=(left[-1]-right[-1]+len(right)+len(left))//2+4
    f=lambda d:edge_kick(h+d,24,20)-edge_kick(h,24,20)
    assert snapshot(model,0)==Counter(right+left)
    assert snapshot(model,-1)==Counter([r-1 for r in right]+[l+1 for l in left])
    for t in range(last+1):
        p,u,y=[snapshot(model,t+dt) for dt in (-1,0,1)]
        lo,hi=min(u)-1,max(u)+1
        def equation(i):
            return y[i]-2*u[i]+p[i]
        valid=True
        for i in range(lo,hi+1):
            v=equation(i)
            assert v==min(1,u[i-1])-2*min(1,u[i])+min(1,u[i+1])
            if v!=f(u[i+1]-u[i])-f(u[i]-u[i-1]):
                valid=False
        assert valid==compatible(dense(u,lo,hi))
        if not valid:
            return t+1
    return None


def main():
    count=0
    for gaps in product((3,4,5,6),repeat=4):
        a,b,c,d=gaps
        for g in (1,2):
            assert check([0,-a,-a-b],[g,g+c,g+c+d]) is None
            count+=1
    print("three against three, gaps 3 through 6",count)
    assert check([0,-2],[10])==7
    assert check([0,-2],[11]) is None
    print("close pair and left launch at 10 or 11",check([0,-2],[10]),check([0,-2],[11]))
    m=ranks([0,-9,-18],[10,19,28,37])
    print("rank offsets",m[2])
    for t in [0,5,6,15,40]:
        print(t,sorted(snapshot(m,t).elements()))


if __name__=="__main__":
    main()
