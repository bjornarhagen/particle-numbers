"""Explicitly intersect clipped received sets and compare with the directed gap."""
from itertools import product
from noisy_receipt import gap


if __name__=="__main__":
    cases=0
    for s in range(12):
        for t in range(s,12):
            for a,b,d,e in product(range(s+1),range(t+1),range(4),range(4)):
                p=range(max(0,a-d),min(s,a+d)+1)
                q=range(max(0,b-e),min(t,b+e)+1)
                collides=any(x<=y and s-x<=t-y for x,y in product(p,q))
                assert collides==(gap(s,a,t,b)<=d+e)
                cases+=1
    print("clipped comparisons",cases)
