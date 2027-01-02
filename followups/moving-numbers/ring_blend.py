"""A hidden launch coin and a fixed terminal-weight score."""
from fractions import Fraction as F
from ring_cubic import responses,value
from ring_scores import cost,check,control

SETTINGS=((F(1,2),F(270,1000)),(F(1),F(177,1000)))
SAME=F(11,32)


def blend(a,q,w=SAME):
    p,r=responses(a,q,2,2),responses(a,q,2,3)
    return tuple(tuple(w*s+(1-w)*t for s,t in zip(i,j)) for i,j in zip(p,r))


def test(q,c):
    pair=[blend(a,q) for a in (0,1)]
    cap=F(1,2)
    u,v=[value([t+c*z for z,_,t in rows],cap) for rows in pair]
    t=(u+v)/2
    d,m=check(pair,c,t,cap,depth=0)
    assert d==(u-v)/2
    n=cost(d,m)
    assert n<control(q)
    return t,2*d,n


if __name__=="__main__":
    for q,c in SETTINGS:
        t,g,n=test(q,c)
        print("clock, score, threshold, gap, sufficient, uniform necessary",
              q,c,float(t),float(g),n,control(q))
