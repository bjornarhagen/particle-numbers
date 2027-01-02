"""Enumerate the possible pairs in the first two events, ignoring waiting times."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
from ring_hidden_family import family
from ring_replacement import replace
from ring_donation_cost import law


def events(t,x,y):
    for z,p in enumerate(t[x][y]):
        choices = [j for j,w in enumerate((x,y)) if w==z] or [2]
        for j in choices:
            yield z,j,F(p,len(choices))


def joint(t,i,j,a,b):
    initial = (3,3,1,0)
    data = defaultdict(F)
    for z,u,p in events(t,initial[i],initial[j]):
        next_types = [z]+[v for k,v in enumerate(initial) if k not in (i,j)]
        for _,v,q in events(t,next_types[a],next_types[b]):
            data[u,v] += p*q
    return data


if __name__ == "__main__":
    tables = [replace(family(s),F(1,2)) for s in (0,1)]
    changes = []
    for i,j in combinations(range(4),2):
        for a,b in combinations(range(3),2):
            x,y = [joint(t,i,j,a,b) for t in tables]
            if x==y:
                continue
            changes.append((i,j,a,b))
            assert all(x[u,v]==y[u,v] for u in (0,1) for v in range(3))
            for s,data in enumerate((x,y)):
                assert tuple(data[2,v] for v in range(3))==law(s)[1:]
    assert changes==[(0,1,0,1)]
    print("18 two-contact plans, unique informative plan",changes)
