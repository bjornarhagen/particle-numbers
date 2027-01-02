"""Check reduced equations in every literal light-light-heavy state."""
from fractions import Fraction as F
from itertools import product
from ring_packet import edges
from ring_walk import after
from ring_stop import one, two, law

n=5
checks=0
for q in (F(1,5),1):
    def prob(state):
        if len(state)==1:
            return F(1)
        lights=sorted((x,t) for x,t in state if x<2)
        [(y,u)]=[(x,t) for x,t in state if x>=2]
        pos=[(t-u)*(1 if y==2 else -1)%n for x,t in reversed(lights)]
        if len(lights)==1:
            return one(n,q)[pos[0]]
        return two(n,q,sum(x for x,t in lights),2)[pos[0]*n+pos[1]]

    for i,a,b in product((0,1),(0,1),(2,3)):
        for x,y,z in product(range(n),repeat=3):
            s=((i,x),(a,y),(b,z))
            p=prob(s)
            assert 2*q*p==sum(r*(prob(t)-p) for t,r,l in edges(s,n))
            checks+=1
    assert two(n,q,1,1)[0]==after(n,1,1,1,q)
    assert all(x+y==2*z for x,y,z in zip(*(law(n,q,w) for w in ("IIB","AAB","IAB"))))
print("literal Bellman identities",checks)
