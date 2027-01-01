"""Enumerate counts by direct emission from each pair of species."""
from itertools import product
from collections import Counter


def emit(w):
    x=w[0]
    for y in w[1:]:
        x="".join(y if s=="I" else "IB" if s=="A" else "IA" for s in x)
    return x.count("I"),x.count("A"),x.count("B")


if __name__=="__main__":
    p,t=0,1
    for n in range(1,13):
        dist=Counter(emit(w) for w in product("AB",repeat=n))
        assert set(dist)=={(p,a,t-a) for a in range(t+1)}
        assert all(dist[i,a,b]==dist[i,b,a] for i,a,b in dist)
        p,t=t,p+t
    print("length 12 extreme multiplicities",min(dist.values()),max(dist.values()))
