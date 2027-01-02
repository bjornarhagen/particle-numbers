"""Independent feasibility test by relaxing directed difference constraints."""
from fractions import Fraction as F
from itertools import combinations
from optical_network import cycles, tolerance, offset


def feasible(y,e,b):
    edges = []
    for (i,j),w in y.items():
        edges += [(j,i,(1+e)*w-b),(i,j,b-(1-e)*w)]
    d = {i:0 for u,v in y for i in (u,v)}
    for _ in range(len(d)):
        for i,j,c in edges:
            if d[j]>d[i]+c:
                d[j] = d[i]+c
        if all(d[j]<=d[i]+c for i,j,c in edges):
            return True
    return False


if __name__=="__main__":
    edges = list(combinations(range(5),2))
    count = 0
    for mask in range(1,1024,5):
        y = {(j,i):F(10*(j-i)+k%4+1,10)
             for k,(i,j) in enumerate(edges) if (mask>>k)&1}
        t = tolerance(y)
        assert t<1 and feasible(y,t,offset(y,t))
        if t:
            e = t*F(9999,10000)
            # At least one lower interval endpoint must work if any offset works.
            candidates = [x/k-e*r/abs(k) for x,k,r in cycles(y) if k] or [F(0)]
            assert not any(feasible(y,e,b) for b in candidates)
        for b in (F(-1,10),0,F(1,10)):
            eta = F(1,20)
            assert feasible(y,eta,b)==all(abs(x-k*b)<=eta*r for x,k,r in cycles(y))
        count += 1
    print(count,"graphs checked at threshold and three fixed offsets")
