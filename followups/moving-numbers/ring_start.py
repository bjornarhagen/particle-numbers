"""Uniformized visible CDF on the ring, unit hop and contact rates."""
from fractions import Fraction as F
from math import exp
from collections import defaultdict


def cdf(n,same,uniform,t,steps=240):
    # Total proposal rate 6 both before and after the first reaction.
    v={j:1/n for j in range(n)} if uniform else {0:1.}
    w=exp(-6*t)
    survival=0.
    for m in range(steps+1):
        survival+=w*sum(v.values())
        w*=6*t/(m+1)
        u=defaultdict(float)
        for j,p in v.items():
            p/=6
            if isinstance(j,int):
                u[(j+1)%n]+=p
                u[(j+(-1 if same else 1))%n]+=p
                if not j:
                    u[(0,0)]+=p
                u[j]+=(4-int(not j))*p
            else:
                x,y=j
                for d in (-1,1):
                    u[((x+d)%n,y)]+=p/2
                    u[(x,(y+d)%n)]+=p/2
                u[((x-1)%n,(y-1)%n)]+=p
                u[j]+=(3-(x==0)-(y==0)-(x==y))*p
        v=u
    assert steps+2>6*t
    return 1-survival,w/(1-6*t/(steps+2))


if __name__=="__main__":
    for t in (0.5,1,2,4,6,8,10,15,20):
        diff=[]
        for uniform in (True,False):
            x,y=[cdf(5,b,uniform,t) for b in (True,False)]
            assert max(x[1],y[1])<1e-16
            diff.append(y[0]-x[0])
        assert diff[0]>0
        print("time, opposite minus like (uniform, together)",t,*[round(d,8) for d in diff])
