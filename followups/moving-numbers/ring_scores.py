"""A fixed score, an interval certificate and a finite trial bound."""
from fractions import Fraction as F
from math import ceil
from ring_cubic import responses,interval
from ring_mixture import bound
from ring_stop import law
from ring_affinity import necessary,exp_bracket


def check(pair,c,t,cap,lo=F(0),hi=None,depth=4):
    if hi is None:
        hi=cap
    v=d=None
    for a,rows in enumerate(pair):
        margin=[]
        moments=[]
        for row in rows:
            z=(c-t)*row[0]
            margin.append((1-2*a)*(z-t*row[1]+(1-t)*row[2]))
            moments.append(-((c-t)**2*row[0]+t**2*row[1]+(1-t)**2*row[2]))
        u,w=(lo,hi) if a else (F(0),cap)
        new=bound(interval(margin,u,w),depth)
        high=-bound(interval(moments,u,w),depth)
        d=new if d is None else min(d,new)
        v=high if v is None else max(v,high)
    assert 0<c<1 and 0<t<1
    return d,v


def cost(d,v,branches=1):
    assert 0<d<=1 and 0<v<=1 and branches in (1,2)
    factor=F(4606 if branches==1 else 5299,1000)
    assert exp_bracket(factor)[0]>100*branches
    return ceil(2*(v+d/3)*factor/(d*d))


def control(q):
    return necessary(*(law(5,q,name) for name in ("IIB","IAB")))


cases=[
    ("1/2","1/4",[".2335 .229153"]),
    ("1","1/4",[".13094 .128364"]),
    ("1/2","1/2",[".244 .234873",".35 .289460"]),
    ("1","1/2",[".1392 .134288",".226 .193164"]),
    ("1/2","1/2",[".25452 .240586"])
]


if __name__=="__main__":
    for q,cap,settings in cases:
        q,cap=F(q),F(cap)
        cells=[(0,cap)] if len(settings)==1 else [(0,F(3,8)),(F(3,8),cap)]
        counts=[]
        for (lo,hi),setting in zip(cells,settings):
            c,t=map(F,setting.split())
            d,v=check([responses(a,q) for a in (0,1)],c,t,cap,lo,hi)
            counts.append(cost(d,v,len(settings)))
        assert max(counts)<control(q)
        print("rate, cap, scores, sufficient, uniform necessary",q,cap,len(settings),
              max(counts),control(q))
