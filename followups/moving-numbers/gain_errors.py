"""An even centered stock distortion can corrupt a balanced zero."""
from fractions import Fraction as Q
from itertools import product


def reader(u,d,inner,cap):
    if inner<abs(u)<d: return cap if u>0 else -cap
    return Q(0)


def perturb(x,r,d,inner):
    # A fixed profile for both height populations. Reflect it about zero.
    u=r-abs(x)
    return reader(u,d,inner,Q(1))


def cases(d,inner,eps):
    r=1-d
    cap=2/(d*d-inner*inner)
    cuts=sorted({Q(0),Q(1),r-d,r-inner,r,r+inner,r+d})
    intervals=list(zip(cuts,cuts[1:]))+list(zip([-b for b in cuts[1:]],[-a for a in cuts[:-1]]))
    mass=center=result=Q(0)
    for a,b in intervals:
        if a==b: continue
        x=(a+b)/2
        weight=(b-a)*(1+eps*perturb(x,r,d,inner))/2
        mass+=weight
        center+=weight*x
        for y in (-1,1):
            result+=weight*y*reader(x+y*r,d,inner,cap)/2
    assert mass==1 and center==0
    assert result==eps*cap*(d-inner)==2*eps/(d+inner)
    return result


if __name__=="__main__":
    for d,q in product([Q(1,2),Q(1,4),Q(1,10)], [Q(0),Q(1,2),Q(9,10)]):
        print(d,q,"bias at one percent",cases(d,q*d,Q(1,100)))
