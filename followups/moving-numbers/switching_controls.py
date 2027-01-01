"""Exhaust all short bath sequences with the same two laws."""
from itertools import product
from fractions import Fraction as Q
from switching_bath import damping
from mixing_reader import act, example
from blind_tables import basis


if __name__=="__main__":
    I,A,B=basis(3)
    w=(1,1,2)
    ops=list(product(map(example,[(1,1,1),(2,2,0)]),[(1,2,1),(2,1,3)]))
    trials=0
    for schedule in product(ops,repeat=4):
        x,r=B,I
        decay=Q(1)
        for T,b in schedule:
            x,r=act(T,b,x),act(T,b,r)
            decay*=damping(T,b,w)
        bounds=[Q(a,t) for a,t in zip(x,r)]
        assert min(bounds)<=2<=max(bounds)
        assert abs(Q(sum(x),sum(r))-2)<=2*decay
        trials+=1
    T=example((2,2,0))
    for k in range(1,8):
        if k==1:
            x,r=B,I
        x,r=act(T,(2,2,2),x),act(T,(1,1,1),r)
        assert sum(x)==2**(k+1)*sum(r)
    print("schedules",trials,"mismatched endpoint",Q(sum(x),sum(r)))
