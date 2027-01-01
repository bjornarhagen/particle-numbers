"""Compare a path with its weighted ordered triples, including partial contacts."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import prod


def forward(events):
    u=v=w=z=p=c=Q(0)
    for role,m,s in events:
        if role=="a":
            u+=m*s
            w+=m
        elif role=="b":
            v+=m*s*u
            z+=m*w
        elif role=="c":
            p+=m*v
            c+=m*z
        else:
            raise ValueError(role)
    return p,c


def ordered(events):
    groups=[[i for i,e in enumerate(events) if e[0]==r] for r in "abc"]
    p=c=Q(0)
    for i,j,k in product(*groups):
        if i<j<k:
            m=events[i][1]*events[j][1]*events[k][1]
            p+=m*events[i][2]*events[j][2]
            c+=m
    return p,c


if __name__=="__main__":
    packets=[("a",Q(1,3),-5),("a",Q(2,3),4),
             ("b",Q(3,5),2),("b",Q(2,5),-3),
             ("c",Q(1,4),1),("c",Q(3,4),1)]
    full=prod(sum(m*s for r,m,s in packets if role==r) for role in "ab")
    assert full==0
    marks=set()
    n=0
    for order in permutations(packets):
        p,z=forward(order)
        assert (p,z)==ordered(order)
        assert abs(p-full)<=15*(1-z)
        marks.add(z)
        n+=1
    print("orders, distinct marks",n,len(marks))
    for i in range(101):
        q=Q(i,100)
        events=[("a",q,5),("b",1,-3),("a",1-q,5),("c",1,0)]
        p,z=forward(events)
        assert z==q and abs(p+15)==15*(1-z)
    print("sharp examples",101)
