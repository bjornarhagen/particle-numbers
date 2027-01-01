"""A literal four-site movement and a retry bound with exact fractions."""
from fractions import Fraction as Q
from itertools import product
from weight_cost import SIX
from whole_word import packet


def actual(x,y,steps,r):
    return [tuple(map(sum,zip(*(packet(SIX,v,y[(j+r+d)%4]) for d in steps)))) for j,v in enumerate(x)]


def pulse(p,k):
    return [p if i==k else (0,0,0,0) for i in range(4)]


if __name__=="__main__":
    I,A,B,C=SIX[0]
    for i,j,k in product(range(4),repeat=3):
        x,y,z=pulse(A,i),pulse(B,j),pulse(B,k)
        seen=[]
        for r in range(4):
            xy=actual(x,y,(0,0,2,2),r)
            out=actual(xy,z,(0,0,1,1),r)
            seen.append(tuple(map(sum,zip(*out))))
        assert seen.count((0,0,0,0))==3
        assert max(seen)==tuple(4*a for a in packet(SIX,packet(SIX,A,B),B))
    assert Q(15,16)**72<=Q(1,100)<Q(15,16)**71
    print("64 location triples. Smallest independent attempts for 99 percent at 16 sites",72)
