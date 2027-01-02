"""Check label-blind projection with fresh headings, and an explicit failure."""
from itertools import product
from collections import defaultdict
from ring_headings import transitions


def project(s):
    return tuple(sorted((int(x>=2),p,d) for x,p,d in s))


def row(s,retain):
    out=defaultdict(int)
    for t,v,w in transitions(s,5,retain):
        out[project(t),w]+=v
        out[project(s),0]-=v
    return dict(out)


seen={}
checks=0
for x,y,u,v,j in product(range(4),range(4),(-1,0,1),(-1,0,1),range(5)):
    s=((x,0,u),(y,j,v))
    value=row(s,0)
    assert seen.setdefault(project(s),value)==value
    checks+=1
x=((0,0,0),(2,0,1))
y=((1,0,0),(2,0,1))
assert project(x)==project(y) and row(x,1)!=row(y,1)
print("fresh-heading generator checks",checks,"and a matched-survivor counterexample")
