"""Exact weighted cancellation against every one-point reading function."""
from collections import defaultdict
from fractions import Fraction as Q


weights={
    -3:[0,8,0,0,-8,-8,0,0,8],
    -2:[0,-4,0,0,4,4,0,0,-4],
    -1:[0,2,-2,8,16,26,18,8,0],
    0:[4,-1,10,5,0,0,0,0,0],
    2:[-4,-9,-13,-12,-12,-13,-9,-4,0],
}


def cases():
    for m,row in weights.items():
        for b,w in enumerate(row,-4):
            if w:
                yield Q(m,4),b,1,w
                yield Q(m,4),-b,-1,-w


if __name__=="__main__":
    points=defaultdict(int)
    total=cost=count=0
    for a,b,d,w in cases():
        for x in (1,0,-Q(1,2),-Q(1,2)):
            for y in (-1,1):
                u=x+a*(1+d*y)
                points[u,y+b*u]+=w
        total+=b*w
        cost+=abs(w)
        count+=1
    assert not any(points.values())
    assert (total,cost,count)==(152,448,54)
    print("queries, coordinates, target, absolute mass",count,len(points),total,cost)
    print("unavoidable maximum error",Q(total,cost))
