"""A competing independent clock and one extra nondestructive observation at most."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from statistics import median
from one_view import weight
from unforced_weight import transitions
from change_stock import mass
from fresh_splits import cases, price, add, group


@lru_cache(None)
def both(x):
    total=4
    z=defaultdict(F)
    for j,p in enumerate(mass(x,2)):
        if p:
            z[weight(x),j]+=2*p
    z[-1,weight(x)]+=2
    for y,r in transitions(x):
        total+=r
        for k,p in both(y).items():
            z[k]+=r*p
    return {k:v/total for k,v in z.items()}


def record(x):
    p=both(x)
    return tuple(p.get((i,j),F(0)) for i in range(-1,weight(x)+1)
                 for j in range(weight(x)+1) if i<0 or i>=j)


if __name__=="__main__":
    for p in (0,1):
        results=[]
        for w in (11,12):
            for x,y in cases(w):
                if not p and sum(x[2:])<2:
                    continue
                arms=[(add(x,p),add(y,p))]
                cost=price(arms,record)
                old=price(arms,lambda z:mass(z,2))
                assert cost[0]<=old[0]
                results.append((old[0]/cost[0],cost[0],group(x),x))
        print("added pairs, covered, min median max savings, worst cost",p,len(results),
              min(results)[0],median(z[0] for z in results),max(results)[0],max(z[1] for z in results))
        print("highest ratio and largest cost",max(results)[-1],max(results,key=lambda z:z[1])[-1])
