"""Exact lobe propagation along timed crossing events. Inputs never give digits to a gate."""
from fractions import Fraction as Q
from itertools import product
from packet_shear import blank, express, receive, first


# At each label: direction, list of (driver, fixed vector field, sign).
graph=[
    (1,[]),(1,[]),(-1,[]),
    (-1,[(0,"vertical",1),(1,"vertical",1)]),
    (-1,[(0,"vertical",1),(1,"vertical",-1)]),
    (1,[(3,"horizontal",1),(4,"shear",1)]),
    (1,[(2,"vertical",1)]),
    (-1,[(5,"vertical",1),(6,"vertical",1)]),
]


def events(gates):
    time=[4*(i+1) for i in range(len(gates))]
    transfers=[]
    for i,(direction,wires) in enumerate(gates):
        for j,mode,sgn in wires:
            assert i>j and gates[j][0]==-direction
            transfers.append((Q(time[i]+time[j],2),i,j,mode,sgn))
    order=sorted(transfers)
    # Every packet has propagation support within a unit interval.
    # Consecutive crossing bands sharing a track are disjoint.
    for i in range(len(gates)):
        used=[t for t,a,b,_,_ in order if i in (a,b)]
        assert all(t-s>1 for s,t in zip(used,used[1:]))
    return order


def evolve(seeds,gates,order):
    fields=list(seeds)+[blank() for _ in range(len(gates)-len(seeds))]
    for t,i,j,mode,sgn in order:
        fields[i]=receive(fields[i],fields[j],mode,sgn)
    return fields


if __name__=="__main__":
    order=events(graph)
    print("time, receiving track, driver and interaction")
    for step in order:
        print(*step)
    tests=0
    for a,b,c in product(range(-3,4),repeat=3):
        for k in (-2,0,2):
            seeds=[express(a,k),express(b,-k),express(c,k-1)]
            fields=evolve(seeds,graph,order)
            assert first(fields[-1])==(a+b)*(a-b)+c
            assert fields[:3]==seeds
            tests+=1
    print("signed cases with reused drivers",tests)
