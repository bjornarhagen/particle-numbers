"""Nontermination of randomly oriented AB contacts. Integer path counts."""
from fractions import Fraction as Q


def roots(p,steps=80):
    lo,hi=Q(0),Q(1)
    for _ in range(steps):
        mid=(lo+hi)/2
        if p*(mid*mid+mid+1)<1:
            lo=mid
        else:
            hi=mid
    return lo,hi


def histories(a,b,n):
    live={(a,b):1}
    for _ in range(n):
        new={}
        for (i,j),v in live.items():
            for k,l in ((i+2,j-1),(i-1,j+2)):
                if k*l:
                    new[k,l]=new.get((k,l),0)+v
        live=new
    return live


def bounds(a,b,n):
    live=histories(a,b,n)
    r=Q(619,1000)
    assert r*r+r>1
    upper=Q(sum(live.values()),2**n)
    lower=upper-sum(v*(r**i+r**j) for (i,j),v in live.items())/Q(2**n)
    return max(Q(0),lower),upper


if __name__=="__main__":
    for i,j in ((1,1),(1,2),(2,2),(3,3),(4,4),(8,8)):
        lo,hi=bounds(i,j,400)
        print("start, survival bounds x 10^10 rounded outward",i,j,lo*10**10//1,-(-hi*10**10//1))
        assert hi-lo<Q(1,10**9)
    for p in (Q(2,5),Q(1,2),Q(3,5)):
        l,h=roots(p)
        assert p*(l*l+l+1)<1<=p*(h*h+h+1)
        print("p, one-coordinate base",p,format(float(h),".9f"))
